"""RNA-protein docking in the viewer: a protein the user supplies against the conformations RCV holds.

The engine side is `rnafold3d.rnp` (the protein, the stem/loop split of the RNA, the knowledge-based
contact potential, the FFT search, the loop refinement and the report); this file is what the window talks
to. It keeps the proteins read in this session, runs the docking as an ordinary RCV job so that progress,
cancelling and the job list work as they do for a prediction, and turns the result into what the window
shows: the ranked poses with their interface numbers, the conformation table, the footprint and the
mapping score, and the stability reading.

What the window may say, and what it may not. The score is a **ranking of poses**, measured on the
benchmark of `docs/RNP_DOCKING.md`: it is not an affinity, it is not in kcal/mol, and a pose is not a
prediction that this protein binds this RNA. The conformation the run picks is the one that fits best
among those RCV predicted, which is not the same as the conformation the cell uses. Every number the
window shows carries the sentence that says which of the two it is.
"""
from __future__ import annotations

import secrets
import threading
import time
from pathlib import Path

import numpy as np

from . import rcvfile
from .jobs import Job, plural, whole_number

PROTEIN_LIMIT = 6              # proteins kept per session
MAX_RESIDUES = 2000
MAX_CONFORMATIONS = 24         # a run over more than this many conformations is refused: it would take hours

_PROTEINS = {}
_LOCK = threading.Lock()


# ------------------------------------------------------------------------------------ the protein
def parse_protein(text, name='', chains=None):
    """Read a protein structure and keep it under a handle; returns what the window shows before a run."""
    from rnafold3d.rnp import protein as PR
    text = text.decode('utf-8', 'replace') if isinstance(text, (bytes, bytearray)) else str(text)
    found = PR.chains_in(text=text)
    want = [c for c in (chains or []) if c]
    if not want:
        want = [c['chain'] for c in found if c['kind'] == 'protein']
    if not want:
        raise ValueError('this file holds no protein chain')
    prot = PR.read_protein(text=text, chains=want, name=name or 'protein')
    if prot.n_residues > MAX_RESIDUES:
        raise ValueError(f'this protein has {prot.n_residues} residues; RCV docks up to {MAX_RESIDUES}')
    handle = secrets.token_hex(5)
    rec = {'handle': handle, 'name': name or 'protein', 'protein': prot, 'text': text,
           'chains': found, 'used': want, 'created': time.time()}
    with _LOCK:
        _PROTEINS[handle] = rec
        for old in sorted(_PROTEINS.values(), key=lambda r: r['created'])[:-PROTEIN_LIMIT]:
            _PROTEINS.pop(old['handle'], None)
    return protein_summary(handle)


def protein_summary(handle):
    rec = _PROTEINS.get(handle)
    if rec is None:
        raise KeyError('this protein is no longer loaded: choose the file again')
    prot = rec['protein']
    out = dict(prot.summary())
    out.update({'handle': handle, 'name': rec['name'], 'chains_in_file': rec['chains'],
                'chains_used': rec['used'],
                'sequence_preview': out['sequence'][:120] + ('…' if len(out['sequence']) > 120 else '')})
    return out


def protein_of(handle):
    rec = _PROTEINS.get(handle)
    if rec is None:
        raise KeyError('this protein is no longer loaded: choose the file again')
    return rec['protein']


def protein_from_path(path, chains=None):
    p = Path(path)
    if not p.exists():
        raise ValueError(f'no such file: {path}')
    raw = p.read_bytes()
    if raw[:2] == b'\x1f\x8b':
        import gzip
        raw = gzip.decompress(raw)
    return parse_protein(raw, name=p.name, chains=chains)


# ------------------------------------------------------------------------------------ the job
class RnpDockJob(Job):
    """Dock one protein against the chosen conformations of an ensemble."""

    kind = 'rnpdock'
    STAGES = (('protein', 'Protein'), ('rna', 'Conformations'), ('dock', 'Docking'), ('report', 'Analysis'))

    def __init__(self, state, params):
        entry = state.entries.get(params.get('document') or '')
        if entry is None:
            raise ValueError('unknown ensemble')
        self.entry = entry
        self.params = dict(params or {})
        self.protein_info = protein_summary(self.params.get('protein') or '')
        doc = entry.doc
        n = len(doc['conformations'])
        which = self.params.get('conformations')
        if which in (None, '', 'all'):
            self.which = list(range(n))
        elif which == 'first':
            self.which = [0]
        else:
            self.which = sorted({int(k) for k in which if 0 <= int(k) < n})
        if not self.which:
            raise ValueError('no conformation was chosen')
        if len(self.which) > MAX_CONFORMATIONS:
            raise ValueError(f'RCV docks against at most {MAX_CONFORMATIONS} conformations at once; '
                             f'{len(self.which)} were chosen')
        name = doc.get('name') or 'ensemble'
        super().__init__(state, f'RNA–protein docking: {self.protein_info["name"]} on {name}')
        self.result = {}
        self.poses = []
        self.analysis = {}
        self._targets = {}
        self._raw = None

    # ---------------------------------------------------------------- reporting
    def info(self):
        out = super().info()
        out['result'] = dict(self.result or {}, protein=self.protein_info,
                             conformations_docked=self.which)
        return out

    def parameters(self):
        p = self.params
        return {'protein': self.protein_info['name'], 'chains': self.protein_info['chains_used'],
                'conformations': self.which, 'exhaustiveness': p.get('exhaustiveness', 'standard'),
                'poses': int(p.get('poses', 10)), 'site': list(p.get('site') or []),
                'motif': p.get('motif') or None,
                'flexible_loops': bool(p.get('flexible_loops', True)),
                'soft_loops': bool(p.get('soft_loops', True)),
                'cores': self.n_jobs, 'seed': int(p.get('seed', 20260101))}

    @property
    def n_jobs(self):
        import os
        want = whole_number(self.params, 'cores', 0, low=0, high=64, what='cores')
        return want or max(1, (os.cpu_count() or 2) // 2)

    def table(self):
        """Everything the window shows after a run."""
        return {'poses': self.poses, 'analysis': self.analysis, 'result': self.result,
                'parameters': self.parameters(), 'protein': self.protein_info}

    # ---------------------------------------------------------------- the run
    def run(self):
        from rnafold3d.rnp import dock as D, potential as KB, report as RP
        from rnafold3d.rnp.rnaside import RnaTarget
        doc = self.entry.doc
        coords = rcvfile.doc_coords(doc)
        p = self.params

        self.stage('protein', 'active')
        prot = protein_of(p['protein'])
        info = self.protein_info
        self.stage('protein', 'done', f'{plural(info["residues"], "residue")}')
        self.note(f'{info["name"]}: {plural(info["residues"], "residue")} in '
                  f'{plural(len(info["chains_used"]), "chain")}, net charge {info["net_charge"]:+.1f}'
                  + (f', with {", ".join(info["metals"])}' if info['metals'] else '') + '.')

        self.stage('rna', 'active')
        targets = [RnaTarget.from_document(doc, coords, k) for k in self.which]
        for t, k in zip(targets, self.which):
            t.label = (doc['conformations'][k].get('label') or f'conformation {k + 1}')
        comp = targets[0].composition()
        self.stage('rna', 'done', f'{targets[0].n} nt, {comp["stem"]} paired')
        self.note(f'{targets[0].n} nucleotides: {comp["stem"]} in helices (kept rigid) and '
                  f'{comp["flexible"]} in loops or free ends (re-sampled against the protein). '
                  f'{plural(len(targets), "conformation")} to dock.')
        if not KB.available():
            self.note('The knowledge-based contact table is not installed, so the score runs on its '
                      'physical terms alone.', 'warning')

        self.stage('dock', 'active')
        site = tuple(int(x) for x in (p.get('site') or []))
        cfg = D.DockConfig(exhaustiveness=str(p.get('exhaustiveness', 'standard')),
                           keep_poses=int(p.get('poses', 10)), site=site,
                           seed=int(p.get('seed', 20260101)), workers=self.n_jobs,
                           flexible_loops=bool(p.get('flexible_loops', True)),
                           soft_loops=bool(p.get('soft_loops', True)))
        t0 = time.time()
        total = len(targets)

        def progress(i, stage, done, of):
            frac = (i + (0.6 * done / max(of, 1) if stage == 'search' else 0.6 + 0.4 * done / max(of, 1))) / total
            self.progress = 0.1 + 0.8 * min(frac, 1.0)
            rate = (time.time() - t0) / max(frac, 1e-3)
            self.eta_s = max(0.0, rate * (1 - frac))
            self.stage('dock', 'active', f'conformation {i + 1} of {total}, '
                                         f'{"search" if stage == "search" else "refinement"} {done}/{of}')

        res = D.dock_ensemble(targets, prot, config=cfg, progress=progress,
                              log=lambda t: self.note(t, 'info'))
        self._raw = res
        self._targets = {k: t for k, t in zip(self.which, targets)}
        self.stage('dock', 'done', f'{plural(sum(len(c["poses"]) for c in res["conformations"]), "pose")} '
                                   f'in {(time.time() - t0) / 60:.1f} min')

        self.stage('report', 'active')
        self.analysis = analyse(res, targets, self.which, doc, prot, motif=p.get('motif'),
                                expected=site or None)
        best = res['conformations'][res['best_conformation']]
        self.poses = [_pose_row(i, q, self.which[res['best_conformation']]) for i, q in enumerate(best['poses'])]
        self.result = {'best_conformation': self.which[res['best_conformation']],
                       'best_score': best['best'], 'poses': len(best['poses']),
                       'conformations': self.analysis['conformations'],
                       'mapping': self.analysis['mapping'],
                       'seconds': round(time.time() - t0, 1),
                       'parameters': self.parameters()}
        self.note(self.analysis['stability']['verdict'])
        self.note('The score ranks poses; it is not an affinity and not a prediction that this protein '
                  'binds this RNA. The measured limits are in the user guide.', 'warning')
        self.stage('report', 'done', f'conformation {self.which[res["best_conformation"]] + 1}')


def _pose_row(i, pose, conformation):
    """One row of the pose table (the arrays that only the 3D view needs are left out)."""
    return {'rank': i + 1, 'conformation': conformation, 'score': round(float(pose['score']), 2),
            'cluster_size': int(pose.get('cluster_size', 1)),
            'buried_area': pose['buried_area'], 'contacts': pose['contacts'],
            'hydrogen_bonds': pose['hydrogen_bonds'], 'salt_bridges': pose['salt_bridges'],
            'single_stranded_share': pose['single_stranded_share'],
            'stem_contacts': pose['stem_contacts'], 'loop_contacts': pose['loop_contacts'],
            'interface_nucleotides': pose['interface_nucleotides'],
            'interface_residues': pose['interface_residues'],
            'split': {k: (None if v is None else round(float(v), 2)) for k, v in (pose.get('split') or {}).items()},
            'terms': {k: round(float(v), 3) for k, v in (pose.get('weighted') or {}).items()},
            'loop_refinement': pose.get('loop_refinement')}


def analyse(res, targets, which, doc, prot, motif=None, expected=None):
    """The reading of a finished run: footprint, mapping score, conformation table, stability."""
    from rnafold3d.rnp import report as RP
    best_i = res['best_conformation']
    best = res['conformations'][best_i]
    target = targets[best_i]
    seq = doc['sequence']
    fp = RP.footprint(best['poses'], len(seq))
    mapping = RP.mapping(fp, seq, expected=expected, motif=motif)
    if not mapping.get('available'):
        # without an expected site, say how well the poses agree with each other instead
        mapping = {'available': False, 'reason': mapping.get('reason'),
                   'footprint_nucleotides': mapping.get('footprint_nucleotides', []),
                   'agreement': round(float(np.mean([v for v in fp if v > 0])) if (fp > 0).any() else 0.0, 3)}
    ranks = [k + 1 for k in which]
    table = RP.conformation_table(res, ranks=ranks)
    for row in table['rows']:
        row['conformation'] = which[row['conformation']]
        row['label'] = doc['conformations'][row['conformation']].get('label') or f'conformation {row["conformation"] + 1}'
    stab = RP.stability(res, target, seq, poses=best['poses'],
                        reliability=_reliability(doc, which[best_i]), rmsf=_rmsf(doc))
    stab['conformations'] = table
    return {'footprint': fp.round(3).tolist(), 'mapping': mapping, 'conformations': table,
            'stability': stab, 'potential': res.get('potential', {}),
            'elements': target.elements, 'composition': target.composition()}


def _reliability(doc, k):
    """The per-nucleotide reliability index of this conformation, when the document carries one."""
    conf = doc['conformations'][k]
    vals = conf.get('plddt')
    if vals:
        return [float(v) if v is not None else float('nan') for v in vals]
    try:
        from rnafold3d import qa
        from rnafold3d.structure_io import Residue
        if not qa.available():
            return None
        coords = rcvfile.doc_coords(doc)[k]
        names = doc['atoms']['names']
        residues = []
        for ri, r in enumerate(doc['residues']):
            atoms = {names[r['first_atom'] + q]: coords[r['first_atom'] + q].astype(float)
                     for q in range(r['n_atoms'])}
            residues.append(Residue(ri + 1, doc['sequence'][ri], r.get('comp') or doc['sequence'][ri], atoms))
        p = qa.predict(doc['sequence'], residues, qa.load_weights())
        return [round(float(v) * 100.0, 1) for v in p['per_residue']]
    except Exception:
        return None


def _rmsf(doc):
    """How much each nucleotide moves across the ensemble (A), after superposing the conformations."""
    try:
        coords = rcvfile.doc_coords(doc)
        if len(coords) < 2:
            return None
        idx = []
        names = doc['atoms']['names']
        for r in doc['residues']:
            for q in range(r['n_atoms']):
                if names[r['first_atom'] + q] == "C4'":
                    idx.append(r['first_atom'] + q)
                    break
            else:
                idx.append(r['first_atom'])
        X = coords[:, idx, :]
        ref = X[0]
        fitted = []
        for k in range(len(X)):
            A, B = ref - ref.mean(0), X[k] - X[k].mean(0)
            U, S, Vt = np.linalg.svd(B.T @ A)
            d = np.sign(np.linalg.det(Vt.T @ U.T))
            R = Vt.T @ np.diag([1, 1, d]) @ U.T
            fitted.append(B @ R.T)
        F = np.stack(fitted)
        return np.sqrt(((F - F.mean(0)) ** 2).sum(axis=2).mean(axis=0)).round(2).tolist()
    except Exception:
        return None


# ------------------------------------------------------------------------------------ exports
def pose_for(job, index=0):
    """One pose for the main window: the protein as a trace per chain, and what it touches."""
    from rnafold3d.rnp import dock as D
    res = job._raw
    if not res:
        raise KeyError('this run has no pose yet')
    best = res['conformations'][res['best_conformation']]
    if not 0 <= int(index) < len(best['poses']):
        raise KeyError('no such pose')
    pose = best['poses'][int(index)]
    prot = protein_of(job.params['protein'])
    placed = D._place(prot, np.array(pose['rotation'], float), np.array(pose['centroid'], float))
    chains = {}
    for ri in range(placed.n_residues):
        at = placed.residues[ri]['atoms']
        pt = at.get('CA')
        if pt is None:
            pt = np.mean(list(at.values()), axis=0) if at else None
        if pt is None:
            continue
        chains.setdefault(placed.res_chain[ri], []).append(
            {'residue': ri, 'name': placed.res_name[ri], 'number': placed.res_number[ri],
             'xyz': [round(float(c), 2) for c in pt]})
    k = job.which[res['best_conformation']]
    return {'conformation': k, 'rank': int(index) + 1, 'score': round(float(pose['score']), 2),
            'chains': [{'chain': c, 'residues': v} for c, v in chains.items()],
            'interface_residues': pose['interface_residues'],
            'residues': pose['interface_nucleotides'],
            'contacts': pose['contacts'], 'name': job.protein_info['name']}


def complex_pdb(job, index=0):
    """The RNA and the docked protein as one PDB file."""
    from rnafold3d.cli import write_complex
    from rnafold3d.rnp import dock as D
    import io
    import tempfile
    res = job._raw
    best = res['conformations'][res['best_conformation']]
    pose = best['poses'][int(index)]
    prot = protein_of(job.params['protein'])
    placed = D._place(prot, np.array(pose['rotation'], float), np.array(pose['centroid'], float))
    target = pose.get('refined_target') or job._targets[job.which[res['best_conformation']]]
    with tempfile.NamedTemporaryFile('r+', suffix='.pdb', delete=False) as fh:
        path = fh.name
    write_complex(path, target, placed,
                  remarks=[f'RCV {job.protein_info["name"]} docked on conformation '
                           f'{job.which[res["best_conformation"]] + 1}',
                           f'score {pose["score"]:.2f} - a ranking, not an affinity'])
    text = Path(path).read_text()
    Path(path).unlink(missing_ok=True)
    return text


def to_csv(job):
    """The pose table as CSV, in the order the window shows."""
    head = ['rank', 'conformation', 'score', 'cluster_size', 'buried_area_total', 'buried_area_rna_stem',
            'buried_area_rna_loop', 'contacts', 'stem_contacts', 'loop_contacts', 'hydrogen_bonds',
            'salt_bridges', 'single_stranded_share', 'stem_score', 'loop_score', 'interface_nucleotides']
    out = [','.join(head)]
    for r in job.poses:
        out.append(','.join(str(v) for v in [
            r['rank'], r['conformation'] + 1, r['score'], r['cluster_size'],
            round(r['buried_area']['total'], 1), round(r['buried_area']['rna_stem'], 1),
            round(r['buried_area']['rna_loop'], 1), r['contacts'], r['stem_contacts'], r['loop_contacts'],
            r['hydrogen_bonds'], r['salt_bridges'], r['single_stranded_share'],
            r['split'].get('stem'), r['split'].get('loop'),
            '"' + ' '.join(str(i + 1) for i in r['interface_nucleotides']) + '"']))
    return '\n'.join(out) + '\n'
