"""RCV on the public evaluation targets of Nucleo (Joshi et al. 2026, Das lab), next to Nucleo's published scores.

Nucleo, the method that came first in the RNA category of CASP17, is evaluated in its paper on 60 RNA-containing
structures determined after its training cutoff (30 June 2025). The inputs and experimental references of 32 of
them are public (https://github.com/RNA-Structure-AI-HHMI/nucleo, dataset nucleo-eval). This benchmark takes the
21 that are one RNA chain without protein or DNA (`targets.json`), predicts them with the RCV engine from the
sequence alone and scores the models the way the Nucleo paper scores its own.

  fetch     the experimental references from the Nucleo repository (pinned commit), in the numbering of the target
            (references/ for the scores; references_bonded/ for base pairs and contacts, see below)
  run       predict every target (5 models); templates and junction shapes only from structures released before
            the target itself, which is the rule of the Nucleo evaluation ("a per-target cutoff, the target's
            release date")
  evaluate  tables and report in results/
  paired    two RCV runs target by target, with a bootstrap interval of the mean difference
  table     several runs side by side (--compare), with the Nucleo models made on this computer
  follows   a run with --template-models: the first conformation against the model it was given
  check     score the same models with the scorer of the Nucleo repository and report the differences

Usage (repository root; ViennaRNA and US-align 20241108 installed):
  python benchmark/nucleo_eval/compare.py fetch
  python benchmark/nucleo_eval/compare.py run --workers 15          # -> runs_v078
  python benchmark/nucleo_eval/compare.py evaluate

Scores: TM-score normalised by the experimental structure, US-align on C1' atoms with the residues paired by
their numbers (the larger of `-TMscore 6` and `-TMscore 2`), exactly the `tm` of `benchmark/scoring` in the Nucleo
repository. C1' reads 0.002 to 0.03 higher than the C3' convention of CASP, so these numbers are not to be mixed
with the CASP16 and CASP17 tables of this repository.

Numbering of the references. A reference holds the observed nucleotides only. The scorer of the Nucleo paper lets
US-align place them on the target sequence by their letters; next to an unobserved stretch that can put a
nucleotide on the wrong side (mol9: A67, bonded to C66, is placed as A71 behind the unobserved loop 68-71; mol14:
C66 as C72; 9nam: two nucleotides). references/ follows the paper, so that the scores compare with the published
ones (`check`: equal to 0.0001). references_bonded/ keeps bonded nucleotides on consecutive numbers; with it the
same models score up to 0.016 higher on these three targets, and it is what the base-pair and contact analyses
read (pair_sources.py, distance_maps.py). In 9g4j one nucleotide of the target sequence (213) has no counterpart
inside a continuous stretch of the deposited chain; it stays unpaired in the scores.

Fairness. The numbers of Nucleo are its published ones (rMSA alignments, templates under the same per-target
date rule, 75 structures per target, the five with the highest pLDDT, relaxed). RCV uses no alignment and no
neural network. One class of the template library holds one structure; `--supplement` (default: the file of
tools/build_template_library.py --dated-supplement, when it exists) adds the earlier structures of the same
molecules, so that a template that existed before the target is not hidden by a later, better one.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import tempfile
import urllib.request
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))

DOC = json.loads((HERE / 'targets.json').read_text())
TARGETS = DOC['targets']
RAW = f"https://raw.githubusercontent.com/RNA-Structure-AI-HHMI/nucleo/{DOC['commit']}"
SUPPLEMENT = ROOT / 'benchmark' / 'data' / 'pdb_rna_dated_v2.npz'
LABEL = 'RCV 0.7.8'
SYSTEMS = {'post_casp': 'Nucleo post-CASP', 'casp_fleet': 'Nucleo CASP fleet'}


def usalign():
    exe = shutil.which('USalign')
    if not exe:
        sys.exit('US-align not found (conda install -c bioconda usalign)')
    return exe


def selected(a):
    only = set(filter(None, a.only.split(',')))
    return [t for t in TARGETS if (not only or t['id'] in only) and t['length'] <= a.max_length]


# ------------------------------------------------------------------------------------------- references
def _subsequence_map(part, whole, linked=None):
    """{index in part: index in whole} for `part`, the observed residues of `whole` in their order: a global
    alignment of identical letters with gaps only in `part`, in which a residue that follows its predecessor
    directly scores more than one after a gap (so unobserved stretches become few, long gaps). linked[i]: residue
    i of `part` is bonded to residue i - 1 in the structure, so no gap may stand between the two. The letters
    alone cannot place a residue next to an unobserved loop when the same letter stands on both sides of it
    (mol9: A67 or A71 beside the loop 68-71); the bond can."""
    import numpy as np
    n, m = len(part), len(whole)
    NEG = -1e9
    W = np.frombuffer(whole.encode(), np.uint8)
    prev = np.full(m + 1, NEG)                     # prev[j]: best score with the last placed residue on whole[j - 1]
    backs = []
    for i in range(1, n + 1):
        match = np.zeros(m + 1, bool)
        match[1:] = W == ord(part[i - 1])
        cur = np.full(m + 1, NEG)
        back = np.zeros(m + 1, int)
        if i == 1:
            cur[match] = 2.0
        else:
            pm = np.maximum.accumulate(prev)
            arg = np.zeros(m + 1, int)
            best, at = NEG, 0
            for k in range(m + 1):
                if prev[k] > best:
                    best, at = prev[k], k
                arg[k] = at
            bonded = linked is not None and linked[i - 1]
            for j in np.nonzero(match)[0]:
                cont = prev[j - 1] + 1.0
                gap = pm[j - 2] - 0.5 if j >= 2 and not bonded else NEG
                if max(cont, gap) < NEG / 2:
                    continue
                cur[j], back[j] = (cont + 2.0, j - 1) if cont >= gap else (gap + 2.0, arg[j - 2])
        backs.append(back)
        prev = cur
    j = int(np.argmax(prev))
    if prev[j] < 0:
        raise ValueError('the reference is not a subsequence of the target')
    out = {}
    for i in range(n, 0, -1):
        out[i - 1] = j - 1
        j = int(backs[i - 1][j])
    return out


def reference_chain(path):
    """(sequence, residues [{atom: xyz}], linked) of the RNA chain of a reference file of the Nucleo repository;
    linked[i]: residue i is bonded to residue i - 1 (O3'-P below 2.5 A; without these atoms, C4'-C4' below 7.5 A)."""
    import numpy as np
    from rnafold3d.structure_io import read_structure
    chains, _meta = read_structure(path)
    chs = list(chains.values())
    if len(chs) != 1:
        raise ValueError(f'{Path(path).name}: {len(chs)} RNA chains, expected one')
    res = [r for r in chs[0].residues if "C1'" in r.atoms]
    linked = [False]
    for a_, b_ in zip(res, res[1:]):
        if "O3'" in a_.atoms and 'P' in b_.atoms:
            linked.append(float(np.linalg.norm(np.array(a_.atoms["O3'"]) - np.array(b_.atoms['P']))) < 2.5)
        elif "C4'" in a_.atoms and "C4'" in b_.atoms:
            linked.append(float(np.linalg.norm(np.array(a_.atoms["C4'"]) - np.array(b_.atoms["C4'"]))) < 7.5)
        else:
            linked.append(False)
    return ''.join(r.base for r in res), [r.atoms for r in res], linked


def write_numbered(dest, seq, atoms_by_pos):
    """Plain ATOM records, chain A, residue numbers = target positions (1-based)."""
    lines, serial = [], 1
    for k in sorted(atoms_by_pos):
        for name, xyz in atoms_by_pos[k].items():
            if name.startswith('H'):
                continue
            col = f' {name:<3s}' if len(name) < 4 else name
            lines.append(f"ATOM  {serial:5d} {col} {seq[k]:>3s} A{k + 1:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                         f"  1.00  0.00          {name[0]:>2s}")
            serial += 1
    Path(dest).write_text('\n'.join(lines + ['END']) + '\n')


def cmd_fetch(a):
    c = Path(a.cache)
    (c / 'references').mkdir(parents=True, exist_ok=True)
    for t in TARGETS:
        src = c / 'nucleo' / t['reference']
        if not src.exists():
            local = Path(a.nucleo) / t['reference'] if a.nucleo else None
            src.parent.mkdir(parents=True, exist_ok=True)
            if local and local.exists():
                shutil.copyfile(local, src)
            else:
                print('  download', t['reference'])
                with urllib.request.urlopen(f"{RAW}/{t['reference']}", timeout=300) as r:
                    src.write_bytes(r.read())
        seq, res, linked = reference_chain(src)
        # 1. for the scores: residues placed by their letters, as the sequence-dependent alignment of US-align
        #    places them in the scorer of the Nucleo paper (`check` confirms the same TM-scores)
        m = _subsequence_map(seq, t['sequence'])
        write_numbered(c / 'references' / f"{t['id']}.pdb", t['sequence'], {m[k]: res[k] for k in range(len(res))})
        # 2. for base pairs and contacts: bonded residues keep consecutive numbers (see _subsequence_map)
        try:
            mb = _subsequence_map(seq, t['sequence'], linked)
        except ValueError:                     # a bonded stretch that does not fit the target sequence (9g4j)
            mb = m
        (c / 'references_bonded').mkdir(exist_ok=True)
        write_numbered(c / 'references_bonded' / f"{t['id']}.pdb", t['sequence'], {mb[k]: res[k] for k in range(len(res))})
        moved = sorted((m[k] + 1, mb[k] + 1) for k in range(len(res)) if m[k] != mb[k])
        print(f"  {t['id']}: {len(res)} of {t['length']} nucleotides observed ({t['pdb']}, released {t['release']})"
              + (f"; by the bonds, residues {moved} (number for the scores, number in the chain)" if moved else ''))
    print('ok:', c)


def reference_of(a, t):
    f = Path(a.cache) / 'references' / f"{t['id']}.pdb"
    return f if f.exists() else None


# -------------------------------------------------------------------------------------------------- run
def supplement_path(a):
    if a.supplement == 'off':
        return None
    p = Path(a.supplement) if a.supplement else SUPPLEMENT
    if not p.exists():
        if a.supplement:
            sys.exit(f'{p} does not exist')
        return None
    return p


def given_inputs(a, t):
    """PredictConfig fields from the folders of --alignments and --template-models for one target."""
    out = {}
    if getattr(a, 'alignments', ''):
        f = Path(a.alignments) / f"{t['id']}.json"
        if f.exists():
            out['template_alignments'] = tuple(json.loads(f.read_text()))
    if getattr(a, 'template_models', ''):
        files = sorted((Path(a.template_models) / t['id']).glob('*.pdb'))
        if files:
            out['template_models'] = tuple(str(f) for f in files)
    return out


def cmd_run(a):
    sup = supplement_path(a)
    if sup:
        os.environ['RNAFOLD3D_TEMPLATE_SUPPLEMENT'] = str(sup)      # read by the engine and by its workers
    else:
        os.environ.pop('RNAFOLD3D_TEMPLATE_SUPPLEMENT', None)
    from rnafold3d.predict import predict, PredictConfig
    runs = Path(a.runs)
    stop = None
    if a.until:
        h, m = map(int, a.until.split(':'))
        stop = datetime.datetime.now().replace(hour=h, minute=m, second=0, microsecond=0)
    extra = {}                                 # engine options under test, e.g. --set template_fit_attempts=1
    for kv in filter(None, a.set.split(',')):
        k, v = kv.split('=', 1)
        extra[k] = {'true': True, 'false': False}.get(v.lower(), int(v) if v.lstrip('-').isdigit() else v)
    for t in sorted(selected(a), key=lambda t: t['length']):
        out = runs / t['id']
        if (out / 'metadata' / 'manifest.json').exists() and not a.force:
            print('skip (done)', t['id'])
            continue
        if stop and datetime.datetime.now() >= stop:
            print(f"stop: {a.until} reached before {t['id']}")
            break
        if out.exists():
            shutil.rmtree(out)
        cfg = PredictConfig(n_models=5, trajectories=a.trajectories, seed=a.seed, workers=a.workers,
                            templates=a.templates, template_cutoff=t['release'], motifs=a.motifs, **{**extra, **given_inputs(a, t)})
        print(f"== {t['id']} ({t['length']} nt, templates before {t['release']}) {datetime.datetime.now():%H:%M}",
              flush=True)
        dbn = None
        if a.structures:                       # a given secondary structure; its crossing pairs become restraints
            f = Path(a.structures) / f"{t['id']}.dbn"
            if not f.exists():
                print('   no structure file, target left out', flush=True)
                continue
            dbn = [l.strip() for l in f.read_text().splitlines() if l.strip() and not l.startswith('>')][-1]
            cfg = replace(cfg, pseudoknot_restraints=True)
        try:
            predict(t['sequence'], out, name=t['id'], dbn=dbn, config=cfg, log=None)
        except Exception as e:            # one failed target must not end the series
            print('   FAILED', type(e).__name__, e, flush=True)
            continue
        man = json.loads((out / 'metadata' / 'manifest.json').read_text())
        print('   ', man['statistics'], flush=True)


# --------------------------------------------------------------------------------------------- scoring
TM_RE = re.compile(r'TM-score=\s*([0-9.]+)')


def _atoms_of(path):
    """{residue number: [ATOM lines]} of the first chain of a PDB file, or of an mmCIF file via the reader."""
    text = Path(path).read_text()
    if Path(path).suffix.lower() == '.cif' or text.lstrip().startswith('data_'):
        from rnafold3d.structure_io import read_structure
        chains, _meta = read_structure(path)
        ch = next(iter(chains.values()))
        out = {}
        for r in ch.residues:
            out[r.index] = r
        return out, 'cif'
    out, chain = {}, None
    for line in text.splitlines():
        if line.startswith('ATOM'):
            if chain is None:
                chain = line[21]
            if line[21] == chain:
                out.setdefault(int(line[22:26]), []).append(line)
        elif line.startswith('TER') and out:
            break
    return out, 'pdb'


def tm_score(model, reference):
    """TM-score of a model against the reference as the Nucleo paper computes it (module text). The model is cut
    to the residues the reference has, both carry the target's numbering, and the two residue-paired modes of
    US-align are run on C1' atoms; the larger value counts."""
    ref_nums = {int(l[22:26]) for l in Path(reference).read_text().splitlines() if l.startswith('ATOM')}
    res, kind = _atoms_of(model)
    with tempfile.TemporaryDirectory() as tmp:
        cut = Path(tmp) / 'model.pdb'
        if kind == 'pdb':
            lines = [l[:21] + 'A' + l[22:] for k in sorted(res) if k in ref_nums for l in res[k]]
            cut.write_text('\n'.join(lines + ['END']) + '\n')
        else:
            seq = {k: r.base for k, r in res.items()}
            top = max(seq)
            write_numbered(cut, ''.join(seq.get(k, 'N') for k in range(1, top + 1)),
                           {k - 1: r.atoms for k, r in res.items() if k in ref_nums})
        vals = []
        for mode in ('6', '2'):
            p = subprocess.run([usalign(), str(cut), str(reference), '-atom', " C1'", '-mol', 'RNA', '-TMscore', mode],
                               capture_output=True, text=True)
            tms = TM_RE.findall(p.stdout)
            if len(tms) == 2:
                vals.append(float(tms[1]))                # the second line is normalised by the reference
    if not vals:
        raise RuntimeError(f'US-align gave no TM-score for {model}')
    return max(vals)


def _rcv_scores(run, t, ref):
    """[{'tm', 'template' (label of the template of that model), 'released'}] of the first five models; manifest."""
    man = json.loads((run / t['id'] / 'metadata' / 'manifest.json').read_text())
    released = {h.get('label'): h.get('release', '') for h in (man['input'].get('templates') or {}).get('hits', [])}
    out = []
    for cf_ in man['conformers'][:5]:
        label = cf_.get('template') or ''
        out.append({'tm': tm_score(run / t['id'] / cf_['files']['pdb'], ref), 'template': label,
                    'released': released.get(label, '')})
    return out, man


def _mean(xs, nd=3):
    xs = [x for x in xs if x is not None]
    return round(st.mean(xs), nd) if xs else None


def nucleo_cpu_scores(folder, t, ref):
    """Models that Nucleo made on this computer (tools of ~/.rcv/benchmarks/nucleo): TM of the model with the
    highest pLDDT and the best of the five, or None when the target was not run."""
    hits = list(Path(folder).glob(f"{t['id']}/*/fleet_top_5_by_plddt/manifest.tsv"))
    if not hits:
        return None
    rows = list(csv.DictReader(hits[0].open(), delimiter='\t'))
    tms = [tm_score(r['pdb'], ref) for r in rows[:5]]
    return {'top1_tm': round(tms[0], 4), 'best5_tm': round(max(tms), 4), 'n': len(tms)}


def cmd_evaluate(a):
    run = Path(a.runs)
    prev = Path(a.runs_prev) if a.runs_prev else None
    rows = []
    for t in TARGETS:
        ref = reference_of(a, t)
        row = {'target': t['id'], 'pdb': t['pdb'], 'released': t['release'], 'length': t['length'], 'name': t['name'],
               'origin': t['origin'], 'group': t['group']}
        for key in SYSTEMS:
            row[f'nucleo_{key}_top1_tm'] = t['nucleo'][key]['top1_tm']
            row[f'nucleo_{key}_best5_tm'] = t['nucleo'][key]['best5_tm']
        for tag, folder in (('rcv', run), ('rcv_prev', prev)):
            if folder is None or ref is None or not (folder / t['id'] / 'metadata' / 'manifest.json').exists():
                continue
            sc, man = _rcv_scores(folder, t, ref)
            if not sc:
                continue
            row[f'{tag}_top1_tm'] = round(sc[0]['tm'], 4)
            row[f'{tag}_best5_tm'] = round(max(s['tm'] for s in sc), 4)
            row[f'{tag}_template'] = sc[0]['template']
            row[f'{tag}_template_released'] = sc[0]['released']
            if tag == 'rcv':
                row['rcv_valid'] = man['statistics']['valid']
                row['rcv_wall_time_s'] = man['statistics'].get('wall_time_s')
                row['rcv_library'] = (man['input'].get('templates') or {}).get('library') or ''
        if a.nucleo_runs and ref is not None:
            cpu = nucleo_cpu_scores(a.nucleo_runs, t, ref)
            if cpu:
                row['nucleo_cpu_top1_tm'], row['nucleo_cpu_best5_tm'] = cpu['top1_tm'], cpu['best5_tm']
        rows.append(row)
    res = Path(a.results)
    res.mkdir(parents=True, exist_ok=True)
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with (res / 'per_target.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    s = summarise(rows)
    (res / 'summary.json').write_text(json.dumps(s, indent=1))
    (res / 'README.md').write_text(report(rows, s, a))
    print((res / 'README.md').read_text())


def summarise(rows):
    done = [r for r in rows if 'rcv_top1_tm' in r]
    out = {'label': LABEL, 'n_targets': len(rows), 'n_scored': len(done), 'subsets': {}}
    subsets = {'all': done, 'natural': [r for r in done if r['group'] == 'natural'],
               'synthetic': [r for r in done if r['group'] == 'synthetic'],
               'rcv_with_template': [r for r in done if r.get('rcv_template')],
               'rcv_without_template': [r for r in done if not r.get('rcv_template')]}
    for name, rs in subsets.items():
        d = {'n': len(rs)}
        for k in ('rcv_top1_tm', 'rcv_best5_tm', 'rcv_prev_top1_tm', 'rcv_prev_best5_tm', 'nucleo_post_casp_top1_tm',
                  'nucleo_post_casp_best5_tm', 'nucleo_casp_fleet_top1_tm', 'nucleo_casp_fleet_best5_tm',
                  'nucleo_cpu_top1_tm', 'nucleo_cpu_best5_tm'):
            vals = [r[k] for r in rs if k in r]
            if vals:
                d[k] = _mean(vals)
                d[k + '_n'] = len(vals)
        d['rcv_fold_right'] = sum(r['rcv_top1_tm'] >= 0.45 for r in rs)
        d['nucleo_post_casp_fold_right'] = sum(r['nucleo_post_casp_top1_tm'] >= 0.45 for r in rs)
        d['rcv_top1_at_least_nucleo_post_casp'] = sum(r['rcv_top1_tm'] >= r['nucleo_post_casp_top1_tm'] for r in rs)
        out['subsets'][name] = d
    return out


def _f(v, nd=2):
    return '–' if v is None or v == '' else f'{v:.{nd}f}'


def report(rows, s, a):
    L = [f'# Nucleo evaluation set: {LABEL} next to the published scores of Nucleo', '',
         'Generated by `benchmark/nucleo_eval/compare.py evaluate`. The 21 targets are the single-chain RNA targets '
         'among the 32 public targets of the evaluation set of Joshi et al. 2026 (*Improved global accuracy in RNA '
         'structure prediction with Nucleo*): structures released after the training cutoff of Nucleo (30 June 2025). '
         'TM-score normalised by the experimental structure, US-align on C1′ atoms with residues paired by number, '
         'the scorer of the Nucleo repository. The Nucleo columns are its published numbers (alignments, templates, '
         '75 structures per target, the five with the highest pLDDT). RCV: sequence only, five models from 40 '
         'trajectories, templates and junction shapes only from structures released before the target.', '']
    names = {'all': 'All', 'natural': 'Natural RNAs', 'synthetic': 'Designed and selected RNAs',
             'rcv_with_template': 'RCV found a template', 'rcv_without_template': 'RCV found no template'}
    L += ['| Targets | n | RCV model 1 | RCV best of 5 | Nucleo post-CASP model 1 | best of 5 | Nucleo CASP fleet model 1 '
          '| best of 5 | Fold right (TM ≥ 0.45), RCV / Nucleo post-CASP |', '|---|---|---|---|---|---|---|---|---|']
    for key, title in names.items():
        d = s['subsets'].get(key)
        if not d or not d['n']:
            continue
        L.append(f"| {title} | {d['n']} | **{_f(d.get('rcv_top1_tm'), 3)}** | {_f(d.get('rcv_best5_tm'), 3)} | "
                 f"{_f(d.get('nucleo_post_casp_top1_tm'), 3)} | {_f(d.get('nucleo_post_casp_best5_tm'), 3)} | "
                 f"{_f(d.get('nucleo_casp_fleet_top1_tm'), 3)} | {_f(d.get('nucleo_casp_fleet_best5_tm'), 3)} | "
                 f"{d['rcv_fold_right']} / {d['nucleo_post_casp_fold_right']} |")
    has_prev = any('rcv_prev_top1_tm' in r for r in rows)
    has_cpu = any('nucleo_cpu_top1_tm' in r for r in rows)
    L += ['', '| Target | nt | RNA | Origin | RCV model 1 / best of 5 | RCV template (released) |'
          + (' RCV before | ' if has_prev else ' ') + 'Nucleo post-CASP | Nucleo CASP fleet |'
          + (' Nucleo on this CPU, one seed |' if has_cpu else ''),
          '|---|---|---|---|---|---|' + ('---|' if has_prev else '') + '---|---|' + ('---|' if has_cpu else '')]
    for r in rows:
        tpl = f"{r['rcv_template']} ({r.get('rcv_template_released', '')})" if r.get('rcv_template') else '–'
        rcv = f"**{_f(r.get('rcv_top1_tm'))} / {_f(r.get('rcv_best5_tm'))}**" if 'rcv_top1_tm' in r else 'not run'
        line = (f"| {r['target']} | {r['length']} | {r['name']} | {r['origin']} | {rcv} | {tpl} |")
        if has_prev:
            line += f" {_f(r.get('rcv_prev_top1_tm'))} / {_f(r.get('rcv_prev_best5_tm'))} |"
        line += (f" {_f(r['nucleo_post_casp_top1_tm'])} / {_f(r['nucleo_post_casp_best5_tm'])} |"
                 f" {_f(r['nucleo_casp_fleet_top1_tm'])} / {_f(r['nucleo_casp_fleet_best5_tm'])} |")
        if has_cpu:
            line += f" {_f(r.get('nucleo_cpu_top1_tm'))} / {_f(r.get('nucleo_cpu_best5_tm'))} |"
        L.append(line)
    lib = next((r['rcv_library'] for r in rows if r.get('rcv_library')), '')
    L += ['', f'Template library of the RCV run: {lib}.' if lib else '',
          '', 'Not in this benchmark (RCV models one RNA chain): '
          + ', '.join(f"{x['id']} ({x['why']})" for x in DOC['not_included']) + '.', '']
    return '\n'.join(L)


def bootstrap_ci(diffs, n=20000, seed=1):
    import random
    rng = random.Random(seed)
    means = sorted(st.mean(rng.choices(diffs, k=len(diffs))) for _ in range(n))
    return means[int(0.025 * n)], means[int(0.975 * n)]


def cmd_paired(a):
    rows = []
    for t in TARGETS:
        ref = reference_of(a, t)
        if ref is None:
            continue
        pair = []
        for folder in (Path(a.runs_prev), Path(a.runs)):
            if not (folder / t['id'] / 'metadata' / 'manifest.json').exists():
                break
            sc, _man = _rcv_scores(folder, t, ref)
            if not sc:
                break
            pair.append((sc[0]['tm'], max(s['tm'] for s in sc), sc[0]['template']))
        if len(pair) == 2:
            rows.append((t['id'], *pair))
    if not rows:
        sys.exit('no target is in both runs')
    print(f"{'target':10s} {'model 1':>16s} {'best of 5':>16s}  templates")
    for tid, p, q in rows:
        print(f'{tid:10s} {p[0]:.3f} -> {q[0]:.3f}   {p[1]:.3f} -> {q[1]:.3f}   {p[2] or "-"} -> {q[2] or "-"}')
    for k, name in ((0, 'model 1'), (1, 'best of 5')):
        d = [q[k] - p[k] for _t, p, q in rows]
        lo, hi = bootstrap_ci(d)
        print(f'{name}: {st.mean(p[k] for _t, p, _q in rows):.3f} -> {st.mean(q[k] for _t, _p, q in rows):.3f} '
              f'({st.mean(d):+.3f}, 95% interval {lo:+.3f} to {hi:+.3f}; {sum(x > 0.005 for x in d)} better, '
              f'{sum(x < -0.005 for x in d)} worse, n = {len(d)})')


def cmd_table(a):
    """Several runs side by side: model 1 and best of five per target, and the means over the targets every
    column has. --compare 'NAME=FOLDER,NAME=FOLDER+BASE,...': FOLDER+BASE reads a target from BASE when FOLDER
    does not hold it (a run of an option that acts on a few targets, completed by the run without it; such
    values are marked with *). The published Nucleo scores are always shown; --nucleo-runs and
    --nucleo-single-runs add the models made on this computer."""
    cols = []
    for item in filter(None, a.compare.split(',')):
        name, folders = item.split('=', 1)
        cols.append((name.strip(), [Path(f) for f in folders.split('+')]))
    made = [(n, f) for n, f in (('Nucleo here, with alignment', a.nucleo_runs), ('Nucleo here, sequence alone',
                                                                                 a.nucleo_single_runs)) if f]
    rows = []
    for t in selected(a):
        ref = reference_of(a, t)
        if ref is None:
            continue
        row = {'target': t['id'], 'length': t['length'], 'group': t['group'], 'name': t['name'],
               'Nucleo published': (t['nucleo']['post_casp']['top1_tm'], t['nucleo']['post_casp']['best5_tm'], '')}
        for name, folders in cols:
            for k, folder in enumerate(folders):
                if (folder / t['id'] / 'metadata' / 'manifest.json').exists():
                    sc, _man = _rcv_scores(folder, t, ref)
                    if sc:
                        row[name] = (round(sc[0]['tm'], 4), round(max(x['tm'] for x in sc), 4),
                                     ('*' if k else '') + (sc[0]['template'] or ''))
                        break
        for name, folder in made:
            r = nucleo_cpu_scores(folder, t, ref)
            if r:
                row[name] = (r['top1_tm'], r['best5_tm'], '')
        rows.append(row)
    names = [n for n, _f in cols] + ['Nucleo published'] + [n for n, _f in made]
    out = {'columns': names, 'rows': rows, 'means': {}}
    L = ['| Target | nt | ' + ' | '.join(names) + ' |', '|---|---|' + '---|' * len(names)]
    for r in rows:
        cells = []
        for n in names:
            v = r.get(n)
            cells.append('–' if v is None else f"{v[0]:.2f} / {v[1]:.2f}{'*' if v[2].startswith('*') else ''}")
        L.append(f"| {r['target']} | {r['length']} | " + ' | '.join(cells) + ' |')
    groups = (('all', lambda r: True), ('natural', lambda r: r['group'] == 'natural'),
              ('synthetic', lambda r: r['group'] == 'synthetic'))
    for must in ([n for n, _f in cols] + ['Nucleo published'], names):
        common = [r for r in rows if all(n in r for n in must)]
        if not common or (must is names and len(must) == len(cols) + 1):
            continue
        for gname, test in groups:
            rs = [r for r in common if test(r)]
            if not rs:
                continue
            key = f"{gname}, {len(rs)} targets with: {', '.join(must)}"
            out['means'][key] = {n: {'model1': _mean([r[n][0] for r in rs]), 'best5': _mean([r[n][1] for r in rs]),
                                     'fold_right': sum(r[n][0] >= 0.45 for r in rs)} for n in must}
            L.append(f"| **mean, {gname} ({len(rs)})** | | " + ' | '.join(
                (f"**{out['means'][key][n]['model1']:.3f}** / {out['means'][key][n]['best5']:.3f}" if n in must else '') for n in names) + ' |')
            L.append(f"| fold right (TM ≥ 0.45), {gname} | | " + ' | '.join(
                (f"{out['means'][key][n]['fold_right']} of {len(rs)}" if n in must else '') for n in names) + ' |')
    text = '\n'.join(L) + '\n\nEach cell: model 1 / best of five. * taken from the run without the option (it does not act on this target).\n'
    print(text)
    if a.table_out:
        Path(a.table_out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.table_out).with_suffix('.json').write_text(json.dumps(out, indent=1))
        Path(a.table_out).with_suffix('.md').write_text(text)


def cmd_follows(a):
    """A run with --template-models: how closely the first conformation follows the model it was given, and
    what each of the two scores against the experiment."""
    rows = []
    for t in selected(a):
        ref = reference_of(a, t)
        man_f = Path(a.runs) / t['id'] / 'metadata' / 'manifest.json'
        if ref is None or not man_f.exists():
            continue
        man = json.loads(man_f.read_text())
        files = [m['file'] for m in (man['input'].get('templates') or {}).get('models', []) if m.get('used')]
        if not files or not man['conformers']:
            continue
        c = man['conformers'][0]
        model = Path(a.runs) / t['id'] / c['files']['pdb']
        res, _kind = _atoms_of(files[0])
        with tempfile.TemporaryDirectory() as tmp:
            given = Path(tmp) / 'given.pdb'                    # the RNA chain of the given model alone
            given.write_text('\n'.join([l[:21] + 'A' + l[22:] for k in sorted(res) for l in res[k]] + ['END']) + '\n')
            rows.append({'target': t['id'], 'length': t['length'], 'rcv': tm_score(model, ref), 'given': tm_score(given, ref),
                         'similarity': tm_score(model, given), 'from': c.get('template') or 'no template',
                         'valid': man['statistics']['valid'], 'trajectories': man['statistics']['trajectories']})
    if not rows:
        sys.exit('no target of this run has a template model')
    print(f"{'target':10s} {'nt':>4s} {'given model':>12s} {'RCV model 1':>12s} {'RCV vs given':>13s}  first model built from")
    for r in rows:
        print(f"{r['target']:10s} {r['length']:4d} {r['given']:12.3f} {r['rcv']:12.3f} {r['similarity']:13.3f}  {r['from']}")
    d = [r['rcv'] - r['given'] for r in rows]
    lo, hi = bootstrap_ci(d) if len(d) > 1 else (d[0], d[0])
    print(f"{len(rows)} targets: given model {st.mean(r['given'] for r in rows):.3f}, RCV model 1 {st.mean(r['rcv'] for r in rows):.3f} "
          f"({st.mean(d):+.3f}, 95% interval {lo:+.3f} to {hi:+.3f}); TM-score of RCV model 1 against the given model "
          f"{st.mean(r['similarity'] for r in rows):.3f}; first model built from the given model in "
          f"{sum(r['from'].startswith('model ') for r in rows)} of {len(rows)}")
    if a.table_out:
        Path(a.table_out).with_suffix('.json').write_text(json.dumps(rows, indent=1))


def cmd_check(a):
    """The same models through benchmark/scoring of the Nucleo repository (its Python environment and checkout),
    against the reference file of that repository: checks the score and the numbering of the references here."""
    if not (a.nucleo and a.nucleo_python):
        sys.exit('check needs --nucleo (the checkout) and --nucleo-python (the Python of its environment)')
    code = ("import sys, os; sys.path.insert(0, os.path.join(sys.argv[1], 'benchmark'));"
            "from scoring.score import score_pair;"
            "r = score_pair(sys.argv[2], sys.argv[3], tm_only=True).tm; print(r.value if r.is_ok else 'NA')")
    env = {**os.environ, 'NUCLEO_USALIGN': usalign()}
    diffs = []
    for t in selected(a):
        ref = reference_of(a, t)
        man = Path(a.runs) / t['id'] / 'metadata' / 'manifest.json'
        if ref is None or not man.exists():
            continue
        model = Path(a.runs) / t['id'] / json.loads(man.read_text())['conformers'][0]['files']['pdb']
        ours = tm_score(model, ref)
        theirs_ref = Path(a.cache) / 'nucleo' / t['reference']           # the file of the Nucleo repository itself
        p = subprocess.run([a.nucleo_python, '-c', code, a.nucleo, str(model), str(theirs_ref if theirs_ref.exists() else ref)],
                           capture_output=True, text=True, env=env)
        theirs = p.stdout.strip().splitlines()[-1] if p.stdout.strip() else 'NA'
        print(f"{t['id']:10s} here {ours:.4f}   Nucleo scorer {theirs}")
        if theirs != 'NA':
            diffs.append(abs(ours - float(theirs)))
    if diffs:
        print(f'{len(diffs)} models: largest difference {max(diffs):.4f}, mean {st.mean(diffs):.4f}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['fetch', 'run', 'evaluate', 'paired', 'table', 'follows', 'check'])
    ap.add_argument('--cache', default=str(HERE / 'cache'))
    ap.add_argument('--runs', default=str(HERE / 'runs_v078'), help='RCV run')
    ap.add_argument('--runs-prev', default='', help='evaluate, paired: an earlier RCV run')
    ap.add_argument('--nucleo', default='', help='fetch, check: a local checkout of the Nucleo repository')
    ap.add_argument('--nucleo-python', default='', help='check: the Python of the Nucleo environment')
    ap.add_argument('--nucleo-runs', default='', help='evaluate, table: folder with Nucleo models made on this computer')
    ap.add_argument('--nucleo-single-runs', default='', help='table: the same, made from the sequence alone')
    ap.add_argument('--compare', default='', help="table: 'NAME=FOLDER,NAME=FOLDER+BASE,...' (RCV runs)")
    ap.add_argument('--table-out', default='', help='table: write <this>.md and <this>.json')
    ap.add_argument('--supplement', default='',
                    help='run: dated supplement of the template library; "off" for none (default: the built file)')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--trajectories', type=int, default=40)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--only', default='')
    ap.add_argument('--max-length', type=int, default=10 ** 6, help='only targets up to this length')
    ap.add_argument('--until', default='', help='run: start no new target after HH:MM (local time)')
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--results', default=str(HERE / 'results'), help='evaluate: output folder')
    ap.add_argument('--templates', choices=['auto', 'off'], default='auto')
    ap.add_argument('--motifs', choices=['auto', 'off'], default='auto', help='run: junction geometry from the library')
    ap.add_argument('--set', default='', help='run: PredictConfig fields, key=value,... (controls for a comparison)')
    ap.add_argument('--structures', default='', help='run: folder with <target>.dbn, a secondary structure to build '
                    'from (benchmark/pair_sources.py --structures-out); targets without a file are left out')
    ap.add_argument('--alignments', default='', help='run: folder with <target>.json alignments to library chains made '
                    'by another aligner (benchmark/rfam_bridge.py), given to the engine as template_alignments')
    ap.add_argument('--template-models', default='', help='run: folder with <target>/*.pdb models of another '
                    'program, given to the engine as template models (extmodel.py)')
    a = ap.parse_args()
    {'fetch': cmd_fetch, 'run': cmd_run, 'evaluate': cmd_evaluate, 'paired': cmd_paired, 'table': cmd_table,
     'follows': cmd_follows, 'check': cmd_check}[a.command](a)


if __name__ == '__main__':
    main()
