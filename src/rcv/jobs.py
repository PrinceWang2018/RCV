"""Local compute jobs: structure prediction from sequence and pull-guided exploration.

Jobs run the rnafold3d engine in a separate process on this computer's CPU cores (the same executable
in frozen builds, ``python -m rcv engine`` otherwise), report stages, progress, an estimated
time remaining and human-readable notes, and hand the finished ensemble to the viewer.
"""
from __future__ import annotations

import json
import os
import re
import secrets
import subprocess
import threading
import time
from pathlib import Path

import numpy as np

from . import __version__, rcvfile
from .methods import methods_text
from .paths import engine_command, engine_env

SAMPLING = {'fast': (2, 6), 'standard': (4, 8), 'thorough': (8, 16)}     # trajectories per model, minimum


def estimate_trajectory_seconds(n):
    """Rough single-trajectory wall time on one core (seconds), refined from live progress."""
    return 45.0 + 1.0 * n + 0.004 * n * n


def plural(n, word, many=None):
    n = int(n)
    return f'{n} {word if n == 1 else (many or word + "s")}'


# Where a 2D hypothesis comes from, in words (the engine's log names it with a label).
SS_SOURCE = {'vienna_mfe': 'minimum free energy', 'vienna_suboptimal': 'suboptimal', 'user': 'your input',
             'seed': 'current conformation', 'vienna_mfe_probing': 'minimum free energy with probing data',
             'vienna_suboptimal_probing': 'suboptimal with probing data',
             'alignment_consensus': 'consensus of your alignment', 'vienna_pseudoknot': 'with a pseudoknot'}


def hypothesis_source(label):
    """The engine's label of a 2D hypothesis ('vienna_mfe', 'template 8UYJ_A', 'Z-RNA form of ss1 (vienna_mfe)')
    in words for a note; a label RCV does not know comes back unchanged."""
    label = str(label).strip()
    if label.startswith('template '):
        return 'from experimental structure ' + label.split(' ', 1)[1]
    m = re.fullmatch(r'Z-RNA form of (\S+) \((.*)\)', label)
    if m:
        return f'Z-RNA form of {m.group(1)} ({hypothesis_source(m.group(2))})'
    return SS_SOURCE.get(label, label)


def whole_number(params, key, default, low=None, high=None, what=None):
    """An integer option of a request. A missing or empty value gives the default; anything that is not a whole
    number is reported in words (not as "invalid literal for int()"); the value is kept within low..high."""
    v = params.get(key)
    if v is None or v == '':
        v = default
    if isinstance(v, bool) or (isinstance(v, float) and (v != v or v != int(v))):
        raise ValueError(f'{what or key} must be a whole number, not {v!r}')
    try:
        v = int(v)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f'{what or key} must be a whole number, not {str(v)[:30]!r}') from None
    if low is not None:
        v = max(low, v)
    if high is not None:
        v = min(high, v)
    return v


def a_number(params, key, default, low, high, what=None):
    """A decimal option of a request, kept within low..high; text that is not a number is reported in words."""
    v = params.get(key)
    if v is None or v == '':
        return default
    try:
        v = float(v)
    except (TypeError, ValueError):
        raise ValueError(f'{what or key} must be a number, not {str(v)[:30]!r}') from None
    if v != v or v in (float('inf'), float('-inf')):
        raise ValueError(f'{what or key} must be a number, not {v!r}')
    return min(high, max(low, v))


def a_seed(params):
    """The random seed of a request: a whole number from 0 (0 is a seed like any other) to 2**31 - 1."""
    seed = whole_number(params, 'seed', 42, what='the random seed')
    if not 0 <= seed <= 2 ** 31 - 1:
        raise ValueError(f'the random seed must be a whole number from 0 to {2 ** 31 - 1}, not {seed}')
    return seed


def cores_of(params):
    """CPU cores of a request: 1 .. all cores of this computer; by default all but one."""
    cpu = os.cpu_count() or 1
    return whole_number(params, 'cores', 0, 0, cpu, 'the number of CPU cores') or max(1, cpu - 1)


def safe_name(text, default='rna'):
    name = re.sub(r'[^A-Za-z0-9_.-]+', '_', text or '').strip('_.')
    return (name or default)[:60]


def _process_table():
    """{process id: parent id} of every process, from one `ps` call; {} when that is not possible."""
    try:
        out = subprocess.run(['ps', '-A', '-o', 'pid=,ppid='], capture_output=True, text=True, timeout=5).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    table = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) == 2 and f[0].isdigit() and f[1].isdigit():
            table[int(f[0])] = int(f[1])
    return table


def _descendants(pid):
    """Process ids below pid: its children, their children and so on."""
    kids = {}
    for child, parent in _process_table().items():
        kids.setdefault(parent, []).append(child)
    found, todo = [], [pid]
    while todo:
        for c in kids.get(todo.pop(), ()):
            if c not in found:
                found.append(c)
                todo.append(c)
    return found


def stop_process_tree(proc, grace=5.0, all_at_once=False):
    """Stop a program started with subprocess.Popen together with everything it started (the engine's worker
    processes; the programs behind a launcher script). The program is asked to stop first and gets `grace` seconds;
    whatever is still alive then is killed. all_at_once also asks its descendants at the start, for programs that
    do not pass the request on (a shell script). On Windows the tree is ended with taskkill."""
    if proc is None or proc.poll() is not None:
        return
    if os.name == 'nt':
        try:
            subprocess.run(['taskkill', '/PID', str(proc.pid), '/T', '/F'], capture_output=True, timeout=15,
                           creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        except (OSError, subprocess.SubprocessError):
            pass
        if proc.poll() is None:
            proc.kill()
        try:
            proc.wait(grace)
        except subprocess.TimeoutExpired:
            pass
        return
    import signal
    below = _descendants(proc.pid)
    proc.terminate()
    if all_at_once:
        for pid in below:
            try:
                os.kill(pid, signal.SIGTERM)
            except OSError:
                pass
    try:
        proc.wait(grace)
    except subprocess.TimeoutExpired:
        proc.kill()
        try:
            proc.wait(grace)
        except subprocess.TimeoutExpired:
            pass
    if not below:
        return
    alive = _process_table()                    # still running, whoever adopted them
    for pid in below:
        if pid in alive:
            try:
                os.kill(pid, signal.SIGKILL)
            except OSError:
                pass


class Job:
    kind = 'job'
    STAGES = ()

    def __init__(self, state, title):
        self.state = state
        self.id = secrets.token_hex(6)
        self.title = title
        self.status = 'queued'
        self.stages = [{'id': sid, 'label': label, 'state': 'pending', 'detail': ''} for sid, label in self.STAGES]
        self.progress = 0.0
        self.eta_s = None
        self.notes = []
        self.lines = []
        self.document = None
        self.result = {}
        self.error = None
        self.proc = None
        self.cancelled = False
        self.started = time.time()
        self.finished = None
        self._lock = threading.Lock()

    # ---------------------------------------------------------------- reporting
    def note(self, text, level='info', keep=(), lead=''):
        """A line for the progress page. keep: parts of the text that are data (a path, the title of a structure, a
        line of another program); lead: a name in front of the text (the sequence of a batch). Both stay as they are
        when the interface shows the note in another language."""
        full = (str(lead) + str(text))[:500]
        n = {'t': round(time.time() - self.started, 1), 'level': level, 'text': full}
        kept = [k for k in dict.fromkeys(str(k) for k in keep) if k and k in full]
        if kept:
            n['keep'] = kept
        if lead and full.startswith(str(lead)):
            n['lead'] = str(lead)
        with self._lock:
            self.notes.append(n)

    def log(self):
        with self._lock:
            return {'notes': list(self.notes), 'lines': list(self.lines)}

    def diagnosis(self):
        if self.status != 'failed':
            return None
        # A parent job may only say that a pair of predictions could not finish.
        errors = [str(it['error']) for it in self.result.get('items', []) if it.get('error')]
        message = ' '.join([str(self.error), *errors, *self.lines[-15:]]).lower()
        for pattern, advice in (
            ('no space left|disk full', 'Free space in the projects folder and retry.'),
            ('permission denied|read.only file', 'Check write access to the projects folder.'),
            ('out of memory|memoryerror|cannot allocate', 'Reduce the CPU core count and close other jobs.'),
            ('no module named|viennarna', 'Check the local engine installation and ViennaRNA.'),
            ('validation|no valid model', 'Check the secondary structure or try more sampling and a new seed.'),
        ):
            if re.search(pattern, message):
                return advice
        return 'Review the last active stage and the compute log before retrying.'

    def notes_from(self, start):
        """The notes from number `start` on, and how many there are now. info() carries only the newest 60 for the
        progress page; a reader that prints every note (`rcv batch`) follows them by their number."""
        with self._lock:
            return list(self.notes[start:]), len(self.notes)

    def stage(self, sid, state, detail=None):
        for s in self.stages:
            if s['id'] == sid:
                s['state'] = state
                if detail is not None:
                    s['detail'] = detail
            elif state == 'active' and s['state'] == 'active':
                s['state'] = 'done'

    def info(self):
        with self._lock:
            return {'id': self.id, 'kind': self.kind, 'title': self.title, 'status': self.status,
                    'stages': [dict(s) for s in self.stages], 'progress': round(self.progress, 3),
                    'eta_s': None if self.eta_s is None else round(self.eta_s), 'notes': list(self.notes[-60:]),
                    'elapsed_s': round((self.finished or time.time()) - self.started, 1), 'document': self.document,
                    'result': self.result, 'error': self.error, 'diagnosis': self.diagnosis(), 'log_tail': self.lines[-15:],
                    'cancelling': bool(self.cancelled and self.status in ('queued', 'running'))}

    # ---------------------------------------------------------------- lifecycle
    def start(self):
        threading.Thread(target=self._main, daemon=True, name=f'job-{self.id}').start()

    stop_all_at_once = False          # True for programs that do not pass a stop request on to what they started

    def cancel(self):
        self.cancelled = True
        stop_process_tree(self.proc, all_at_once=self.stop_all_at_once)

    def _main(self):
        self.status = 'running'
        try:
            self.run()
            if self.cancelled:
                raise RuntimeError('cancelled')
            self.status = 'done'
            self.progress = 1.0
            self.eta_s = 0
        except Exception as exc:                      # report every failure to the user
            if self.cancelled:
                self.status = 'cancelled'
                self.note('Cancelled by the user.', 'warning')
            else:
                self.status = 'failed'
                self.error = str(exc)
                self.note(str(exc), 'error')
            for s in self.stages:
                if s['state'] == 'active':
                    s['state'] = 'error' if self.status == 'failed' else 'pending'
        finally:
            self.finished = time.time()

    def run(self):
        raise NotImplementedError

    # ---------------------------------------------------------------- engine process
    def run_engine(self, args):
        flags = getattr(subprocess, 'CREATE_NO_WINDOW', 0) if os.name == 'nt' else 0   # no console flash on Windows
        self.proc = subprocess.Popen(engine_command(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     text=True, encoding='utf-8', errors='replace', env=engine_env(), bufsize=1,
                                     creationflags=flags)
        for raw in self.proc.stdout:
            line = raw.rstrip()
            if not line:
                continue
            with self._lock:
                self.lines.append(line)
                if len(self.lines) > 400:
                    del self.lines[:100]
            try:
                self.on_line(line)
            except Exception:                         # never let progress parsing kill a job
                pass
        code = self.proc.wait()
        if self.cancelled:
            raise RuntimeError('cancelled')
        if code != 0:
            raise RuntimeError(self.engine_failure(code))

    no_model_message = ('none of the trajectories gave a model that passed the all-atom validation, so there is no '
                        'conformation to show. Run it again with more sampling (Advanced settings ▸ Sampling ▸ '
                        'Thorough) or another random seed, or give a known secondary structure')

    def engine_failure(self, code):
        """What to tell the user when the engine ended with an error code: the case of no valid model in words, else
        the engine's own one-line error, else the end of its output."""
        if self.result.get('valid') == 0:
            return self.no_model_message
        with self._lock:
            lines = list(self.lines[-60:])
        for line in reversed(lines):
            m = re.search(r'rnafold3d [\w-]+: error: (.+)', line)
            if m:
                return m.group(1).strip()
        tail = [l for l in lines[-6:] if l.strip() and not re.fullmatch(r'[\s{}\[\],]*|\s*"[\w ]+": .*', l)]
        return 'the prediction engine stopped with an error: ' + (' | '.join(tail) or f'exit code {code}')

    # Engine log lines -> stages, progress, notes (format of rnafold3d.predict).
    def on_line(self, line):
        msg = line.split('] ', 1)[-1].strip() if line.startswith('[') else line.strip()
        m = re.match(r'(.+): (\d+) nt; (\d+) secondary-structure hypotheses \((.+)\)', msg)
        if m:
            self.stage('ss', 'done', f'{plural(m.group(3), "hypothesis", "hypotheses")} ({m.group(4)})')
            self.note(f'{plural(m.group(3), "secondary-structure hypothesis", "secondary-structure hypotheses")} from {m.group(4)}.')
            self.progress = max(self.progress, 0.05)
            return
        m = re.match(r'template search: (\d+) significant hit\(s\) in (\S+) s(.*)', msg)
        if m:
            k = int(m.group(1))
            when = m.group(3).strip().strip('()')
            self.note((f'{plural(k, "related experimental structure")} found in the built-in library'
                       if k else 'No related experimental structure in the built-in library: physics-only modelling')
                      + (f' ({when})' if when else '') + f' in {m.group(2)} s.')
            return
        # "... pairs 46/46 [sequence] 'title'": how the template was found stands in brackets (not for the additional
        # template of a part the first one leaves uncovered)
        m = re.match(r'template (\S+) E=(\S+) identity (\S+) coverage (\S+) pairs (\S+) (?:\[[^\]]*\] )?\'(.*)\'', msg)
        if m:
            self.note(f'Template {m.group(1)} ({m.group(6).strip()}): sequence identity {m.group(3)}, '
                      f'covers {m.group(4)} of the sequence, E-value {m.group(2)}.', keep=[m.group(6).strip()])
            return
        m = re.match(r'(ss\d+) (\S+) (\S+) kcal/mol \[([^\]]+)\]', msg)
        if m:
            src = hypothesis_source(m.group(4))
            e = '' if m.group(3) == 'None' else f', ΔG {m.group(3)} kcal/mol'
            self.note(f'{m.group(1)} ({src}{e}): {m.group(2)}')
            return
        m = re.match(r'running (\d+) trajectories on (\d+) worker', msg)
        if m:
            self.total, self.workers = int(m.group(1)), int(m.group(2))
            self.sample_t0 = time.time()
            self.stage('sample', 'active', f'0 of {self.total} trajectories')
            self.note(f'Sampling {plural(self.total, "independent trajectory", "independent trajectories")} on '
                      f'{plural(self.workers, "CPU core")}.')
            per = estimate_trajectory_seconds(getattr(self, 'n_nt', 50))
            self.eta_s = per * -(-self.total // max(1, self.workers)) + 10
            return
        m = re.match(r'progress (\d+)/(\d+) trajectories finished', msg)
        if m:
            k, n = int(m.group(1)), int(m.group(2))
            el = time.time() - getattr(self, 'sample_t0', self.started)
            self.progress = 0.08 + 0.82 * k / n
            self.eta_s = el / k * (n - k) + 8 if k else None
            self.stage('sample', 'active', f'{k} of {n} trajectories')
            return
        m = re.match(r'traj\s+(\d+) \[(ss\d+)\] (\w+)\s+score3d=(\S+)\s*(.*)', msg)
        if m:
            self.stage('select', 'active', 'validating and clustering')
            if m.group(3) != 'valid':
                why = re.sub(r"[\[\]']", '', m.group(5).rsplit(' ', 1)[0]).replace('_', ' ') or m.group(3)
                self.note(f'Trajectory {m.group(1)} ({m.group(2)}) rejected by validation: {why}.', 'warning', keep=[why])
            return
        m = re.match(r'(\d+)/(\d+) valid models; exported (\d+) conformers', msg)
        if m:
            self.result.update(valid=int(m.group(1)), trajectories=int(m.group(2)), conformers=int(m.group(3)))
            self.stage('select', 'done', f'{m.group(1)} of {m.group(2)} valid · {plural(m.group(3), "distinct conformation")}')
            self.note(f'{m.group(1)} of {m.group(2)} trajectories passed all-atom validation; '
                      f'{plural(m.group(3), "structurally distinct conformation")} kept.')
            self.progress = max(self.progress, 0.93)
            return
        if msg.startswith('WARNING:'):
            self.note(msg[8:].strip(), 'warning')
        elif 'error:' in msg:
            self.note(msg, 'error')


def sequence_with_modifications(text, extra=None):
    """A sequence, possibly with modified nucleotides ([m6A], [Y], A*G ...; rnafold3d.modifications) -> (canonical
    sequence of parent bases, modifications [{'pos', 'code'}]). Raises ValueError with a readable message."""
    from rnafold3d import modifications as modcat
    raw = _sequence_line(str(text or ''))
    mods = []
    if modcat.has_notation(raw):
        seq, mods, problems = modcat.parse(raw)
        if problems:
            raise ValueError('the sequence has ' + '; '.join(problems[:4]) + ' (modified nucleotides are written in '
                             'brackets, e.g. GGC[m6A]CU, with names from the modification list)')
    else:
        seq = raw
    if not seq or not re.fullmatch(r'[ACGU]+', seq):
        bad = sorted(set(seq) - set('ACGU'))
        raise ValueError(f'unsupported letters {" ".join(bad) or "(empty sequence)"}: the sequence may contain only A, C, '
                         f'G, U (T is read as U) and modified nucleotides in brackets, e.g. GGC[m6A]CU')
    mods += list(extra or ())
    return seq, modcat.normalize(mods, seq)


class PredictJob(Job):
    kind = 'predict'
    STAGES = (('ss', 'Secondary structures'), ('sample', '3D sampling'), ('select', 'Validation and selection'),
              ('load', 'Opening the viewer'))

    def __init__(self, state, params):
        seq, self.modifications = sequence_with_modifications(params.get('sequence', ''), params.get('modifications'))
        if len(seq) < 8:
            raise ValueError('the sequence is too short (at least 8 nt)')
        if len(seq) > 400:
            raise ValueError('sequences longer than 400 nt are outside the engine design range')
        structure = re.sub(r'\s+', '', str(params.get('structure') or ''))
        if structure:                                # checked here, so that it is reported before the run starts
            from rnafold3d.annotate import check_dotbracket
            problem = check_dotbracket(structure, len(seq))
            if problem:
                raise ValueError(problem)
        name = safe_name(params.get('name'), 'rna')
        super().__init__(state, f'{name} · {len(seq)} nt' + (f' · {len(self.modifications)} modified' if self.modifications else ''))
        self.raw_sequence = str(params['sequence'])
        self.probing_kind = str(params.get('probing_kind') or 'SHAPE').upper()
        if self.probing_kind not in ('DMS', 'SHAPE'):
            raise ValueError('Choose SHAPE or DMS.')
        self.sequence, self.name, self.structure, self.n_nt = seq, name, structure, len(seq)
        self.models = whole_number(params, 'models', 8, 1, 50, 'the number of conformations to keep')
        per, low = SAMPLING.get(params.get('sampling') or 'standard', SAMPLING['standard'])
        self.trajectories = whole_number(params, 'trajectories', 0, 0, 2000, 'the number of trajectories') \
            or max(low, per * self.models)
        self.seed = a_seed(params)
        self.templates = 'off' if params.get('templates') in (False, 'off') else 'auto'
        self.zrna = 'auto' if params.get('zrna') in (True, 'auto') else 'off'
        self.zrna_salt = a_number(params, 'zrna_salt', 0.15, 0.005, 6.0, 'the Na+ concentration for Z-RNA')
        self.zrna_binder = bool(params.get('zrna_binder'))
        # optional probing data and alignment of homologs for the 2D hypotheses (checked here, so that a wrong
        # file is reported before the run starts)
        self.probing_text = str(params.get('probing_text') or '')[:4_000_000]
        self.alignment_text = str(params.get('alignment_text') or '')[:4_000_000]
        if not structure and self.probing_text.strip():
            from rnafold3d.ss import parse_reactivities
            self.profile = parse_reactivities(self.probing_text, len(seq))
            if self.probing_kind == 'DMS':
                self.profile = [v if base in 'AC' else None for base, v in zip(seq, self.profile)]
                self.probing_text = '\n'.join(str(v) if v is not None else '-999' for v in self.profile)
                parse_reactivities(self.probing_text, len(seq))
        if not structure and self.alignment_text.strip():
            from rnafold3d.ss import parse_alignment
            parse_alignment(self.alignment_text, seq)
        self.cores = cores_of(params)
        self.out = Path(state.projects_dir) / f'{name}_{time.strftime("%Y%m%d-%H%M%S")}_{self.id}'
        per_traj = estimate_trajectory_seconds(len(seq))
        z_extra = max(2, round(0.25 * self.trajectories)) if self.zrna == 'auto' else 0
        self.eta_s = per_traj * -(-(self.trajectories + z_extra) // self.cores) + 15 + (10 if z_extra else 0)
        self.result = {'out': str(self.out), 'trajectories': self.trajectories, 'cores': self.cores}

    def run(self, *, register=True):
        self.out.parent.mkdir(parents=True, exist_ok=True)
        self.stage('ss', 'active', 'ViennaRNA' if not self.structure else 'from your dot-bracket')
        self.note(f'Prediction of {self.n_nt} nt started on this computer with {plural(self.cores, "CPU core")}; '
                  f'results are saved in {self.out}.', keep=[self.out])
        if self.n_nt > 200:
            self.note('Sequences above 200 nt are outside the tested range; expect long run times and lower accuracy.',
                      'warning')
        seq_arg = self.sequence
        if self.modifications:
            from rnafold3d import modifications as modcat
            seq_arg = modcat.format_sequence(self.sequence, self.modifications)
            self.note(f'Modified nucleotides: {modcat.summary(self.modifications)}. Their pairing parameters enter the '
                      '2D structures; their atoms are placed on the 3D models.', keep=[modcat.summary(self.modifications)])
        args = ['predict', '--sequence', seq_arg, '--name', self.name, '--models', str(self.models),
                '--trajectories', str(self.trajectories), '--seed', str(self.seed), '--workers', str(self.cores),
                '--out', str(self.out), '--templates', self.templates]
        if self.zrna == 'auto':
            args += ['--zrna', 'auto', '--zrna-salt', f'{self.zrna_salt:g}'] + (['--zrna-binder'] if self.zrna_binder else [])
            self.note('Z-RNA prediction is on: a left-handed helix hypothesis is added when the estimate allows it '
                      f'({self.zrna_salt * 1000:g} mM Na+' + (', Z-binding protein' if self.zrna_binder else '') + ').')
        if self.structure:
            args += ['--structure', self.structure]
        else:
            for text, flag, fname in ((self.probing_text, '--shape', 'probing.txt'), (self.alignment_text, '--alignment', 'alignment.txt')):
                if text.strip():
                    (self.out / 'input').mkdir(parents=True, exist_ok=True)
                    (self.out / 'input' / fname).write_text(text, encoding='utf-8')
                    args += [flag, str(self.out / 'input' / fname)]
                    self.note('The 2D structures use your probing data (pseudo-energies).' if flag == '--shape' else
                              'The 2D structures use your alignment (covariation-supported consensus first).')
        self.run_engine(args)
        if not (self.out / 'metadata' / 'manifest.json').exists():
            raise RuntimeError('the engine finished without producing an ensemble')
        self.stage('load', 'active', 'computing energies and ensemble statistics')
        # IDs are derived from coordinates. A batch may reproduce an already open
        # ensemble, so keep its entry local instead of registering and deleting it.
        entry = self.state.read_structures([self.out])
        try:
            from .server import vienna_version
            target = self.out / f'{self.name}.rcv'
            entry.doc['run'] = {
                'raw_sequence': self.raw_sequence, 'app_version': __version__,
                'elapsed_s': round(time.time() - self.started, 2),
                'settings': {k: getattr(self, k) for k in ('models', 'trajectories', 'seed', 'cores',
                    'templates', 'zrna', 'zrna_salt', 'zrna_binder', 'structure', 'modifications')}}
            session = None
            if self.probing_text.strip() and not self.structure:
                from .probing import agreement, reweight
                entry.doc['run']['settings']['probing_kind'] = self.probing_kind
                profile = {'kind': self.probing_kind, 'values': self.profile, 'name': 'Prediction input',
                           'fit': {'agreement': agreement(entry.doc, self.profile, self.probing_kind)}}
                if len(entry.doc['conformations']) > 1:
                    profile['fit']['reweighting'] = reweight(entry.doc, self.profile, self.probing_kind)
                session = {'format': 'rcv.view/1', 'view': {'parts': {'probing': profile}}}
                entry.session = session
            size = rcvfile.write(target, entry.doc, session=session, methods=methods_text(entry.doc, vienna_version()),
                                 provenance_manifest=entry.manifest, app_version=__version__)
            entry.rcv_path = str(target)
            self.result.update(rcv=str(target), rcv_bytes=size)
            self.note(f'Saved {target.name} ({size / 1e6:.2f} MB): all conformations, energies and 2D structures '
                      'in one file.', keep=[target.name])
        except Exception as exc:                     # the ensemble is open anyway; saving can be repeated
            self.note(f'Could not write the .rcv file: {exc}', 'warning', keep=[exc])
            if not register:
                # There is no viewer entry to fall back on for a batch item.
                raise
        self.document = self.state._store(entry, register=register)
        if entry.session:
            self.document['session'] = entry.session
        self.stage('load', 'done', plural(self.document['n_conformations'], 'conformation'))
        return entry


# ------------------------------------------------------------------------------------------- pull
def pull_restraints(original, deformed, residue, max_pulled=3, max_anchors=5, tol=1.5):
    """Distance restraints (C4'-C4') that encode an interactively deformed shape.

    original, deformed: (n, 3) C4' coordinates before/after the drag; residue: the dragged residue (0-based).
    The dragged residue and up to two other strongly moved residues are tied to well-spread anchor residues
    that barely moved, with target distances taken from the deformed shape.
    """
    X0, X1 = np.asarray(original, float), np.asarray(deformed, float)
    n = len(X0)
    disp = np.linalg.norm(X1 - X0, axis=1)
    pulled = [int(residue)]
    for i in np.argsort(-disp):
        if len(pulled) >= max_pulled or disp[i] < 3.0:
            break
        if all(abs(int(i) - p) >= 3 for p in pulled):
            pulled.append(int(i))
    limit = max(1.0, 0.2 * float(disp.max()))
    cand = [i for i in range(n) if disp[i] <= limit and all(abs(i - p) >= 4 for p in pulled)]
    if len(cand) < 3:
        cand = [int(i) for i in np.argsort(disp)[: max(3, n // 3)] if all(abs(int(i) - p) >= 2 for p in pulled)]
    anchors = []
    if cand:
        start = max(cand, key=lambda i: float(np.linalg.norm(X1[i] - X1[residue])))
        anchors.append(start)
        while len(anchors) < min(max_anchors, len(cand)):
            far = max((i for i in cand if i not in anchors),
                      key=lambda i: min(float(np.linalg.norm(X1[i] - X1[a])) for a in anchors))
            anchors.append(far)
    out = []
    for p in pulled:
        for a in anchors:
            out.append({'i': p, 'j': a, 'a': "C4'", 'b': "C4'", 'target': round(float(np.linalg.norm(X1[p] - X1[a])), 2),
                        'tol': tol})
    return out, {'pulled': [p + 1 for p in pulled], 'anchors': [a + 1 for a in sorted(anchors)],
                 'max_displacement_A': round(float(disp.max()), 2)}


class ExploreJob(Job):
    """Sample new stable conformations that realise an interactive pull, then add them to the ensemble."""
    kind = 'explore'
    STAGES = (('ss', 'Secondary structures'), ('sample', 'Pull-guided sampling'), ('select', 'Relaxation and validation'),
              ('load', 'Adding to the ensemble'))
    no_model_message = ('no trajectory reached a stable conformation near the pulled shape that passed the all-atom '
                        'validation, so nothing was added. Try a smaller pull, or pull another residue')

    def __init__(self, state, params):
        entry = state.entries.get(params.get('document'))
        if entry is None:
            raise ValueError('unknown ensemble')
        doc = entry.doc
        n = len(doc['sequence'])
        for key in ('conformation', 'residue', 'deformed'):
            if params.get(key) is None:
                raise ValueError(f'the pull exploration needs "{key}"')
        k = whole_number(params, 'conformation', 0, what='the conformation index')
        residue = whole_number(params, 'residue', 0, what='the residue index')
        if not 0 <= k < len(doc['conformations']):
            raise ValueError(f'conformation index {k} is out of range (0 to {len(doc["conformations"]) - 1})')
        if not 0 <= residue < n:
            raise ValueError(f'residue index {residue} is out of range (0 to {n - 1})')
        try:
            deformed = np.asarray(params['deformed'], float)
        except (TypeError, ValueError):
            raise ValueError('the deformed trace must be a list of x, y, z positions') from None
        if deformed.shape != (n, 3) or not np.isfinite(deformed).all():
            raise ValueError('deformed trace must give one C4\' position per residue')
        names = doc['atoms']['names']
        c4 = []
        for r in doc['residues']:
            sl = names[r['first_atom']:r['first_atom'] + r['n_atoms']]
            if "C4'" not in sl:
                raise ValueError("every residue needs a C4' atom for pull exploration")
            c4.append(r['first_atom'] + sl.index("C4'"))
        import base64
        xyz = np.frombuffer(base64.b64decode(doc['conformations'][k]['coords']), '<f4').reshape(-1, 3)
        original = xyz[c4]
        restraints, info = pull_restraints(original, deformed, residue)
        super().__init__(state, f'Explore pull on {doc["residues"][residue]["name"]}{doc["residues"][residue]["num"]}')
        self.entry, self.k, self.residue, self.restraints, self.pull_info = entry, k, residue, restraints, info
        self.n_nt = n
        self.sequence = doc['sequence']
        mods = [{'pos': m['index'] + 1, 'code': m['code']} for m in doc.get('modifications') or () if m.get('code')]
        if mods:
            from rnafold3d import modifications as modcat
            try:
                self.sequence = modcat.format_sequence(doc['sequence'], modcat.normalize(mods, doc['sequence']))
            except ValueError:
                pass
        self.seed_dbn = doc['conformations'][k]['dbn']
        self.cores = cores_of(params)
        self.trajectories = whole_number(params, 'trajectories', 8, 2, 64, 'the number of trajectories')
        self.models = whole_number(params, 'models', 4, 1, self.trajectories, 'the number of conformations to keep')
        self.out = Path(state.projects_dir) / 'explorations' / f'{safe_name(entry.name)}_pull_{time.strftime("%Y%m%d-%H%M%S")}_{self.id}'
        self.eta_s = estimate_trajectory_seconds(n) * 1.15 * -(-self.trajectories // self.cores) + 20
        self.result = {'out': str(self.out), 'pull': info, 'restraints': len(restraints)}

    def run(self):
        self.out.mkdir(parents=True, exist_ok=True)
        self.stage('ss', 'active', 'current 2D + ViennaRNA alternatives')
        self.note(f'Pulling residue(s) {", ".join(map(str, self.pull_info["pulled"]))} relative to anchors '
                  f'{", ".join(map(str, self.pull_info["anchors"]))} (largest displacement '
                  f'{self.pull_info["max_displacement_A"]} Å): {len(self.restraints)} temporary distance restraints.')
        self.note('Each trajectory is sampled with the restraints as a bias, then relaxed without them, so the result '
                  'is a stable state of the unbiased model near the pulled shape.')
        job = {'seed_structures': [self.seed_dbn], 'pull_restraints': self.restraints, 'relax_steps': 1500,
               'max_structures': 2}
        (self.out / 'pull_job.json').write_text(json.dumps(job, indent=1))
        args = ['predict', '--sequence', self.sequence, '--name', 'pull', '--models', str(self.models),
                '--trajectories', str(self.trajectories), '--seed', str(int(time.time()) % 100000),
                '--workers', str(self.cores), '--out', str(self.out / 'run'), '--job-json', str(self.out / 'pull_job.json')]
        self.run_engine(args)
        self.stage('load', 'active', 'merging new conformations')
        summary, added = self.state.extend_document(self.entry, self.out / 'run')
        self.document = summary
        self.result['added'] = added
        self.stage('load', 'done', f'{len(added)} new conformation(s)')
        self.note(f'{len(added)} new conformation(s) added to the ensemble: {", ".join(added)}.')


# ------------------------------------------------------------------------------------------ batch
def _sequence_line(line):
    """Upper case, T -> U, no spaces and no position numbers (sequences copied from GenBank or a paper read
    "1 ggcagatctg 11 agcctgggag"); [modification] tokens are kept as written."""
    parts = re.split(r'(\[[^\[\]]*\])', re.sub(r'\s+', '', line))
    return ''.join(p if p.startswith('[') else re.sub(r'\d+', '', p).upper().replace('T', 'U') for p in parts)


def parse_fasta(text):
    """FASTA (or one bare sequence) -> [{'name', 'sequence', 'structure'}]; a dot-bracket line after a sequence is
    taken as its known secondary structure."""
    records, cur = [], None
    for raw in str(text or '').splitlines():
        line = raw.strip()
        if not line or line.startswith((';', '#')) or line == '//':      # // ends a GenBank sequence block
            continue
        if line.startswith('>'):
            cur = {'name': line[1:].strip().split()[0] if line[1:].strip() else '', 'sequence': '', 'structure': ''}
            records.append(cur)
            continue
        if cur is None:
            cur = {'name': '', 'sequence': '', 'structure': ''}
            records.append(cur)
        token = line.split()[0]
        if re.fullmatch(r'[().\[\]{}<>]+', token) and cur['sequence']:
            cur['structure'] += token
        else:
            cur['sequence'] += _sequence_line(line)
    seen = {}
    for k, r in enumerate(records, 1):
        base = safe_name(r['name'], f'seq{k}')
        n = seen.get(base, 0)
        seen[base] = n + 1
        r['name'] = base if n == 0 else f'{base}_{n + 1}'
    return [r for r in records if r['sequence']]


class BatchJob(Job):
    """Predict several sequences one after another (each uses all chosen CPU cores) and save one .rcv per sequence."""
    kind = 'batch'
    MAX_SEQUENCES = 100

    def __init__(self, state, params):
        records = params.get('records') or parse_fasta(params.get('fasta', ''))
        # names become folder names: sanitise and de-duplicate whatever the client sent
        seen, clean = {}, []
        for k, r in enumerate(records, 1):
            base = safe_name(str(r.get('name') or ''), f'seq{k}')
            n = seen.get(base, 0)
            seen[base] = n + 1
            clean.append({'name': base if n == 0 else f'{base}_{n + 1}',
                          'sequence': _sequence_line(str(r.get('sequence') or '')),
                          'structure': str(r.get('structure') or '').strip()})
        records = [r for r in clean if r['sequence']]
        if not records:
            raise ValueError('no sequences found in the FASTA input')
        if len(records) > self.MAX_SEQUENCES:
            raise ValueError(f'{len(records)} sequences; a batch can hold at most {self.MAX_SEQUENCES}')
        problems = []
        for r in records:
            try:                                     # modified nucleotides in brackets are allowed (0.7.6)
                seq, _mods = sequence_with_modifications(r['sequence'])
                r['length'] = len(seq)
            except ValueError as exc:
                problems.append(f'{r["name"]}: {exc}')
                continue
            if not 8 <= len(seq) <= 400:
                problems.append(f'{r["name"]}: {len(seq)} nt (8–400 nt supported)')
            elif r.get('structure'):
                from rnafold3d.annotate import check_dotbracket
                problem = check_dotbracket(r['structure'], len(seq))
                if problem:
                    problems.append(f'{r["name"]}: {problem}')
        if problems:
            raise ValueError('; '.join(problems[:6]) + (f' (+{len(problems) - 6} more)' if len(problems) > 6 else ''))
        self.STAGES = tuple((f'item{k}', f'{r["name"]} · {r["length"]} nt') for k, r in enumerate(records))
        super().__init__(state, f'Batch of {plural(len(records), "sequence")}')
        self.records = records
        # the options of a single prediction that also apply to every sequence of a batch (Z-RNA since 0.7.6);
        # probing data and alignments belong to one sequence and are not used here
        self.params = {k: params.get(k) for k in ('models', 'sampling', 'cores', 'seed', 'templates', 'zrna',
                                                  'zrna_salt', 'zrna_binder') if params.get(k) is not None}
        self.unused = [w for k, w in (('probing_text', 'probing data'), ('alignment_text', 'an alignment'))
                       if str(params.get(k) or '').strip()]
        self.cores = cores_of(params)
        a_seed(params)
        self.out = Path(state.projects_dir) / f'batch_{time.strftime("%Y%m%d-%H%M%S")}_{self.id}'
        models = whole_number(params, 'models', 8, 1, 50, 'the number of conformations to keep')
        per, low = SAMPLING.get(params.get('sampling') or 'standard', SAMPLING['standard'])
        traj = max(low, per * models)
        if params.get('zrna') in (True, 'auto'):
            a_number(params, 'zrna_salt', 0.15, 0.005, 6.0, 'the Na+ concentration for Z-RNA')
            traj += max(2, round(0.25 * traj))
        self.estimates = [estimate_trajectory_seconds(r['length']) * -(-traj // self.cores) + 25 for r in records]
        self.eta_s = sum(self.estimates)
        self.items = [{'name': r['name'], 'length': r['length'], 'sequence': r['sequence'], 'status': 'queued'}
                      for r in records]
        self.result = {'out': str(self.out), 'items': self.items, 'cores': self.cores}
        self.current = None

    def log(self):
        log = super().log()
        current = self.current
        if current is not None:
            live = [f'{current.name} · {line}' for line in current.log()['lines']]
            log['lines'] = (log['lines'] + live)[-400:]
        return log

    def cancel(self):
        self.cancelled = True
        current = self.current
        if current is not None:
            current.cancel()

    def info(self):
        cur = self.current
        if cur is not None and self.status == 'running':
            k = next((i for i, it in enumerate(self.items) if it['status'] == 'running'), None)
            if k is not None:
                done = sum(self.estimates[:k])
                self.progress = min(0.99, (done + self.estimates[k] * cur.progress) / sum(self.estimates))
                ratio = 1.0
                if k > 0 and self.items[k - 1].get('elapsed_s'):
                    spent = sum(it.get('elapsed_s', 0) for it in self.items[:k])
                    ratio = max(0.3, min(3.0, spent / max(1.0, done)))
                rest = sum(self.estimates[k + 1:]) * ratio
                self.eta_s = (cur.eta_s if cur.eta_s is not None else self.estimates[k]) + rest
                for s in cur.stages:
                    if s['state'] == 'active':
                        self.stage(f'item{k}', 'active', f'{s["label"]}' + (f' · {s["detail"]}' if s['detail'] else ''))
        return super().info()

    def run(self):
        self.out.mkdir(parents=True, exist_ok=True)
        self.note(f'Batch of {plural(len(self.items), "sequence")} started; each prediction uses '
                  f'{plural(self.cores, "CPU core")}. Results are saved in {self.out}.', keep=[self.out])
        if self.params.get('zrna') in (True, 'auto'):
            self.note('Z-RNA prediction is on for every sequence of the batch.')
        if self.unused:
            self.note(f'{" and ".join(self.unused).capitalize()} {"were" if len(self.unused) > 1 else "was"} given, but '
                      'apply to a single sequence: not used in this batch. Predict that sequence on its own to use '
                      'them.', 'warning')
        for k, (rec, item) in enumerate(zip(self.records, self.items)):
            if self.cancelled:
                break
            params = dict(self.params, name=rec['name'], sequence=rec['sequence'], structure=rec.get('structure', ''),
                          cores=self.cores)
            job = PredictJob(self.state, params)
            job.out = self.out / rec['name']
            job.result['out'] = str(job.out)
            base_note = job.note

            def relay(text, level='info', keep=(), lead='', _n=rec['name'], _base=base_note):
                _base(text, level, keep, lead)
                if level != 'info' or 'Saved' in str(text) or 'passed all-atom validation' in str(text):
                    self.note(text, level, keep, lead=f'{_n}: ')
            job.note = relay
            self.current = job
            item['status'] = 'running'
            self.stage(f'item{k}', 'active', 'starting')
            t0 = time.time()
            try:
                job.status = 'running'
                entry = job.run(register=False)
                doc_summary = job.document
                scores = [c['values'].get('score') for c in entry.doc['conformations'] if c['values'].get('score') is not None]
                best = min(scores) if scores else None
                item['mfe_dbn'] = next((s.get('dbn') for s in (entry.doc.get('provenance') or {}).get('secondary_structures', [])
                                        if s.get('source') == 'vienna_mfe'), None)
                item['dg_mfe'] = next((s.get('energy_kcal_mol') for s in (entry.doc.get('provenance') or {}).get('secondary_structures', [])
                                       if s.get('source') == 'vienna_mfe'), None)
                item['distinct_2d'] = len({c['dbn'] for c in entry.doc['conformations']})
                item['rmsd_max'] = round(max((v for row in entry.doc['ensemble']['rmsd_c4'] for v in row), default=0.0), 2)
                item.update(status='done', n_conformations=(doc_summary or {}).get('n_conformations'), best_score=best,
                            rcv=job.result.get('rcv'), out=str(job.out), valid=job.result.get('valid'),
                            trajectories=job.result.get('trajectories'))
                self.stage(f'item{k}', 'done', f'{plural(item["n_conformations"] or 0, "conformation")}')
                self.note(f'{plural(item["n_conformations"] or 0, "conformation")} in {time.time() - t0:.0f} s.',
                          lead=f'{rec["name"]}: ')
            except Exception as exc:
                if self.cancelled:
                    item['status'] = 'cancelled'
                    self.stage(f'item{k}', 'pending', 'cancelled')
                    break
                item.update(status='failed', error=str(exc))
                self.stage(f'item{k}', 'error', str(exc)[:120])
                self.note(f'failed: {exc}', 'error', lead=f'{rec["name"]} ')
            finally:
                with self._lock:
                    self.lines = (self.lines + [f"{rec['name']} · {line}" for line in job.lines])[-400:]
                item['elapsed_s'] = round(time.time() - t0, 1)
                self.current = None
        self._write_summary()
        ok = [it for it in self.items if it['status'] == 'done']
        if self.cancelled:
            raise RuntimeError('cancelled')
        if not ok:
            raise RuntimeError('no sequence of the batch could be predicted')
        self.note(f'Batch finished: {len(ok)} of {plural(len(self.items), "sequence")} predicted. '
                  'Choose one to open in the viewer; the others stay in the batch folder.')

    def _write_summary(self):
        cols = ['name', 'length', 'status', 'n_conformations', 'best_score', 'dg_mfe', 'distinct_2d', 'rmsd_max',
                'elapsed_s', 'rcv', 'error', 'sequence', 'mfe_dbn']
        lines = [','.join(cols)]
        for it in self.items:
            row = []
            for c in cols:
                v = it.get(c)
                s = '' if v is None else str(v)
                row.append('"' + s.replace('"', '""') + '"' if any(ch in s for ch in ',"\n') else s)
            lines.append(','.join(row))
        try:
            (self.out / 'batch_summary.csv').write_text('\n'.join(lines) + '\n', encoding='utf-8')
            (self.out / 'batch.json').write_text(json.dumps({'items': self.items, 'parameters': self.params}, indent=1),
                                                 encoding='utf-8')
            self.result['summary_csv'] = str(self.out / 'batch_summary.csv')
        except OSError as exc:
            self.note(f'Could not write the batch summary: {exc}', 'warning', keep=[exc])


class VariantJob(BatchJob):
    """Two independent predictions with the same settings, folded sequentially like a FASTA batch."""
    kind = 'variant'

    def __init__(self, state, params):
        from .insight import parse_variants
        from rnafold3d.modifications import format_sequence
        wt = params.get('sequence', '')
        seq, mods = sequence_with_modifications(wt)
        if params.get('sites'):
            _, mutant, changed = parse_variants(params['sites'], seq, limit=1)[0]
            if any(m['pos'] - 1 in changed for m in mods):
                raise ValueError('For edits at modified positions, enter the full variant sequence.')
            variant = format_sequence(mutant, mods)
        else:
            variant = params.get('variant', '')
        target, newmods = sequence_with_modifications(variant)
        if len(target) != len(seq):
            raise ValueError('WT and variant must have the same length. Insertions and deletions are unsupported.')
        if target == seq and newmods == mods:
            raise ValueError('WT and variant are identical.')
        super().__init__(state, dict(params, records=[{'name': 'WT', 'sequence': wt},
                                                       {'name': 'Variant', 'sequence': variant}]))
        self.title = f'WT and variant · {len(seq)} nt'

    def run(self):
        from .comparison import report
        super().run()
        if not all(it.get('rcv') for it in self.items):
            raise RuntimeError('Both predictions are required for comparison. Check the individual results.')
        wt, variant = (rcvfile.read(it['rcv'])[0] for it in self.items)
        result = report(wt, other=variant)
        path = self.out / 'comparison.json'
        path.write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf-8')
        self.result['report'] = str(path)
        self.note('Saved the WT and variant comparison.')


# ------------------------------------------------------------------------------------- AlphaFold 3
class AlphaFold3Job(Job):
    """Runs a local AlphaFold 3 installation (configured in the AlphaFold 3 settings) on one RNA sequence and opens
    every sampled model as one ensemble. RCV writes the input JSON, starts the program and reads the output."""
    kind = 'predict'
    stop_all_at_once = True           # the configured command may be a launcher script
    STAGES = (('input', 'AlphaFold 3 input'), ('run', 'AlphaFold 3 (data pipeline and inference)'),
              ('load', 'Opening the viewer'))
    MARKERS = (('Running data pipeline', 'data pipeline (MSA search)', 0.15),
               ('Featurising', 'featurising the input', 0.35), ('Running model inference', 'model inference', 0.5),
               ('Extracting', 'extracting the structures', 0.85), ('Writing outputs', 'writing the models', 0.9),
               ('Fold job', 'finished', 0.92))

    def __init__(self, state, params):
        from . import alphafold
        seq, self.modifications = sequence_with_modifications(params.get('sequence', ''), params.get('modifications'))
        name = safe_name(params.get('name'), 'rna')
        super().__init__(state, f'{name} · {len(seq)} nt · AlphaFold 3')
        self.sequence, self.name, self.n_nt = seq, name, len(seq)
        self.raw_sequence = str(params['sequence'])
        self.settings = {**alphafold.load_settings(), **(params.get('af3') or {})}
        self.seeds = whole_number({'seeds': params.get('af3_seeds') or self.settings.get('seeds')}, 'seeds', 1, 1, 20,
                                  'the number of AlphaFold 3 seeds')
        self.out = Path(state.projects_dir) / f'{name}_af3_{time.strftime("%Y%m%d-%H%M%S")}_{self.id}'
        self.eta_s = None
        self.result = {'out': str(self.out), 'engine': 'alphafold3', 'seeds': self.seeds}

    def on_line(self, line):
        for key, label, frac in self.MARKERS:
            if key.lower() in line.lower():
                self.stage('run', 'active', label)
                self.progress = max(self.progress, frac)
                self.note(f'AlphaFold 3: {line.strip()[:200]}', keep=[line.strip()[:200]])
                return
        low = line.lower()
        if 'error' in low or 'traceback' in low or 'out of memory' in low:
            self.note(line.strip()[:300], 'error' if 'error' in low else 'warning', keep=[line.strip()[:300]])

    def run(self):
        from . import alphafold
        from .data import build_document
        from .server import Entry
        self.out.mkdir(parents=True, exist_ok=True)
        self.stage('input', 'active')
        msa_free = not self.settings.get('db_dir')
        job = alphafold.input_json(self.name, self.sequence, self.seeds, msa_free=msa_free,
                                   modifications=self.modifications)
        if self.modifications:
            from rnafold3d.modifications import BY_CODE
            used = [m for m in self.modifications if BY_CODE[m['code']]['ccd']]
            left = [m for m in self.modifications if not BY_CODE[m['code']]['ccd']]
            if used:
                self.note(f'{plural(len(used), "modified nucleotide")} passed to AlphaFold 3 as PDB components '
                          f'({", ".join(BY_CODE[m["code"]]["ccd"] + str(m["pos"]) for m in used[:12])}).')
            if left:
                self.note(f'{plural(len(left), "modification")} without a PDB component code '
                          f'({", ".join(m["code"] + str(m["pos"]) for m in left[:12])}) cannot be given to AlphaFold 3; '
                          'those nucleotides are predicted unmodified. The RCV engine models all of them.', 'warning')
        jpath = self.out / f'{self.name}_af3_input.json'
        jpath.write_text(json.dumps(job, indent=1), encoding='utf-8')
        af_out = self.out / 'af3_output'
        af_out.mkdir(exist_ok=True)
        cmd = alphafold.command(self.settings, jpath, af_out)
        self.stage('input', 'done', f'{plural(self.seeds, "seed")} × 5 samples' + (' · without MSA' if msa_free else ''))
        self.note(f'AlphaFold 3 started for {self.n_nt} nt ({plural(self.seeds, "seed")}, 5 samples each'
                  + (', no MSA search' if msa_free else ', with MSA search') + f'); output in {af_out}.', keep=[af_out])
        self.note('Command: ' + ' '.join(cmd)[:400], keep=[' '.join(cmd)[:400]])
        self.stage('run', 'active', 'starting')
        self.progress = 0.05
        flags = getattr(subprocess, 'CREATE_NO_WINDOW', 0) if os.name == 'nt' else 0
        try:
            self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding='utf-8',
                                         errors='replace', bufsize=1, creationflags=flags, cwd=str(self.out))
        except OSError as exc:
            raise RuntimeError(f'could not start AlphaFold 3 ({cmd[0]}): {exc}. Check the AlphaFold 3 settings.') from exc
        for raw in self.proc.stdout:
            line = raw.rstrip()
            if not line:
                continue
            with self._lock:
                self.lines.append(line)
                if len(self.lines) > 400:
                    del self.lines[:100]
            try:
                self.on_line(line)
            except Exception:
                pass
        code = self.proc.wait()
        self.proc.stdout.close()
        if self.cancelled:
            raise RuntimeError('cancelled')
        (self.out / 'af3_log.txt').write_text('\n'.join(self.lines), encoding='utf-8')
        dirs = [d for d in af_out.iterdir() if d.is_dir() and alphafold.is_af3_dir(d)] if af_out.is_dir() else []
        if code != 0 or not dirs:
            tail = [l for l in self.lines[-6:] if l.strip()]
            raise RuntimeError('AlphaFold 3 stopped without models' + (f' (exit code {code})' if code else '') + ': '
                               + (' | '.join(tail) or 'no output') + ' — full log in af3_log.txt')
        self.stage('run', 'done')
        self.stage('load', 'active', 'reading the models and computing energies')
        nm, confs, warnings, info = alphafold.collect_dir(dirs[0])
        doc = build_document(self.name, confs, None, warnings, {**info, 'path': str(dirs[0].resolve())},
                             self.state.py_plugins)
        doc['run'] = {'raw_sequence': self.raw_sequence, 'app_version': __version__,
                      'elapsed_s': round(time.time() - self.started, 2),
                      'settings': {'engine': 'AlphaFold 3', 'seeds': self.seeds, 'msa_free': msa_free,
                                   'modifications': self.modifications}}
        summary = self.state._store(Entry(doc, confs, None, set(warnings), doc['source'], self.name))
        self.document = summary
        entry = self.state.entries.get(summary['id'])
        try:
            from .server import vienna_version
            target = self.out / f'{self.name}.rcv'
            size = rcvfile.write(target, entry.doc, methods=methods_text(entry.doc, vienna_version()),
                                 app_version=__version__)
            entry.rcv_path = str(target)
            self.result.update(rcv=str(target), rcv_bytes=size)
        except Exception as exc:
            self.note(f'Could not write the .rcv file: {exc}', 'warning', keep=[exc])
        self.result.update(conformers=len(confs))
        self.stage('load', 'done', plural(len(confs), 'model'))
        self.note(f'{plural(len(confs), "AlphaFold 3 model")} opened (best ranking score first); colour by Confidence '
                  'to see the pLDDT.')
