"""Does the RNA-protein docking of `rnafold3d.rnp` find the right complex?

The set is deliberately one field: **splicing factors and the intron elements they read**. Every entry is
one protein domain (or tandem domains) with one RNA, solved together, and between them they cover the two
things an RNA offers a protein - a stem-loop whose loop carries the sequence (U1A on U1 snRNA stem-loop II,
U2B'' on U2 stem-loop IV, Nova-2 on its hairpin) and a single strand with no structure at all (the
polypyrimidine tract, the branch point, an exonic splicing enhancer). The second kind is the hard one for
any docking program, and the numbers say so.

Three ways of running it, because they answer different questions:

    bound       the RNA and the protein as the crystal has them. The upper bound: if this fails, nothing
                downstream can work.
    predicted   the RNA predicted by RCV from its sequence (an ensemble), the protein from the complex.
                What a user does, and the case the conformation question belongs to: which conformation
                of the prediction does the protein bind?
    ablation    bound, with the stem/loop treatment switched off, to measure what it is worth.

Scoring is the standard of the docking field (CAPRI / DockQ): fraction of native contacts, interface RMSD,
ligand RMSD, and DockQ with its four quality classes.

    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py fetch
    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py run --mode bound --out benchmark/rnp/runs/bound
    PYTHONPATH=src python benchmark/rnp/dock_benchmark.py report --runs benchmark/rnp/runs/bound
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'src'))

CACHE = ROOT / 'benchmark' / 'rnp' / 'complexes'
RUNS = ROOT / 'benchmark' / 'rnp' / 'runs'
URL = 'https://files.rcsb.org/download/{pdb}.cif'

# pdb, protein chain, RNA chain, what it is. The RNA is the receptor, the protein the moving partner.
TARGETS = [
    ('1URN', 'A', 'P', 'U1A RRM1 on U1 snRNA stem-loop II', 'stem-loop'),
    ('1A9N', 'D', 'R', "U2B'' RRM1 on U2 snRNA stem-loop IV", 'stem-loop'),
    ('4PKD', 'B', 'V', 'U1-70K and U1A on U1 snRNA stem-loop 1', 'stem-loop'),
    ('1EC6', 'B', 'C', 'Nova-2 KH3 on its RNA hairpin', 'stem-loop'),
    ('3D2S', 'D', 'H', 'MBNL1 zinc fingers 3-4 on CGCUGU', 'single strand'),
    ('1B7F', 'A', 'P', 'Sex-lethal RRM1-2 on a U-rich intron element', 'single strand'),
    ('2G4B', 'A', 'B', 'U2AF65 RRM1-2 on the polypyrimidine tract', 'single strand'),
    ('1FXL', 'A', 'B', 'HuD RRM1-2 on an AU-rich element', 'single strand'),
    ('1K1G', 'A', 'B', 'SF1 KH-QUA2 on the intron branch point', 'single strand'),
    ('2ADC', 'A', 'B', 'PTBP1 RRM3-4 on CUCUCU', 'single strand'),
    ('2M8D', 'B', 'A', 'SRSF1 RRM2 on an exonic splicing enhancer', 'single strand'),
    ('2LEB', 'A', 'B', 'SRSF2 RRM on UCCAGU', 'single strand'),
    ('5MPG', 'A', 'B', 'hnRNP A1 RRM1 on UUAGGUC', 'single strand'),
    ('2MXY', 'A', 'B', 'hnRNP C RRM on AUUUUUC', 'single strand'),
    ('4BS2', 'A', 'B', 'TDP-43 RRM1-2 on a UG repeat', 'single strand'),
]

CONTACT = 5.0           # A, what counts as a native contact (CAPRI)
INTERFACE = 10.0        # A, which residues are "interface" for the interface RMSD


def fetch(args, log=print):
    CACHE.mkdir(parents=True, exist_ok=True)
    for pid, *_ in TARGETS:
        p = CACHE / f'{pid}.cif'
        if p.exists() and p.stat().st_size > 1000:
            continue
        log(f'  {pid}')
        with urllib.request.urlopen(URL.format(pdb=pid), timeout=120) as r:
            p.write_bytes(r.read())
    log(f'{len(TARGETS)} complexes in {CACHE}')


# --------------------------------------------------------------------------------------- CAPRI measures
def native_contacts(prot, target, cutoff=CONTACT):
    from rnafold3d.rnp.score import contacts_of
    pairs, _ = contacts_of(prot, target, distance=cutoff)
    return set(pairs)


def dockq(prot_model, prot_native, target_model, target_native, native_pairs=None):
    """fnat, interface RMSD, ligand RMSD and DockQ of a docked pose against the experiment.

    Both proteins must be the same molecule with the same atom order, and both RNAs likewise (the
    model RNA has already been superposed on the native one by the caller when they differ).
    """
    nat = native_contacts(prot_native, target_native) if native_pairs is None else native_pairs
    mod = native_contacts(prot_model, target_model)
    fnat = len(nat & mod) / max(len(nat), 1)
    # interface residues of the native: nucleotides and residues within 10 A of the other molecule
    pn, tn = prot_native.xyz, target_native.receptor.xyz
    d = np.linalg.norm(pn[:, None, :] - tn[None, :, :], axis=2)
    pi = np.unique(prot_native.residue[np.nonzero((d < INTERFACE).any(axis=1))[0]])
    ni = np.unique(np.asarray(target_native.receptor.residue, int)[np.nonzero((d < INTERFACE).any(axis=0))[0]])
    pa = np.nonzero(np.isin(prot_native.residue, pi))[0]
    # the RNA of the model is not the RNA of the experiment when the model was predicted: an experimental
    # chain has missing atoms and a predicted one does not, so the two sides are matched by
    # (nucleotide, atom name) and only the atoms both have are measured
    nat_idx, mod_idx = _match_rna_atoms(target_native, target_model, ni)
    A = np.vstack([pn[pa], tn[nat_idx]]) if len(nat_idx) else pn[pa]
    B = np.vstack([prot_model.xyz[pa], target_model.receptor.xyz[mod_idx]]) if len(nat_idx) else prot_model.xyz[pa]
    irms = _rmsd_after_fit(A, B) if len(A) else float('nan')
    # ligand RMSD: the RNA is the receptor and is already superposed, so this is the protein's own RMSD
    lrms = float(np.sqrt(((prot_model.xyz - pn) ** 2).sum(axis=1).mean()))
    d1 = 1.0 / (1.0 + (irms / 1.5) ** 2)
    d2 = 1.0 / (1.0 + (lrms / 8.5) ** 2)
    q = (fnat + d1 + d2) / 3.0
    return {'fnat': round(float(fnat), 3), 'irmsd': round(float(irms), 2), 'lrmsd': round(float(lrms), 2),
            'dockq': round(float(q), 3), 'capri': capri_class(q), 'native_contacts': len(nat)}


def _match_rna_atoms(native, model, residues):
    """Atom indices of the two RNAs that correspond, restricted to `residues` (by nucleotide and name)."""
    def table(target):
        rec = target.receptor
        res = np.asarray(rec.residue, int)
        return {(int(res[a]), str(rec.name[a]).strip()): a for a in range(len(rec.xyz))}
    want = set(int(r) for r in residues)
    A, B = table(native), table(model)
    keys = sorted(k for k in A.keys() & B.keys() if k[0] in want)
    return np.array([A[k] for k in keys], int), np.array([B[k] for k in keys], int)


def capri_class(q):
    return 'high' if q >= 0.80 else 'medium' if q >= 0.49 else 'acceptable' if q >= 0.23 else 'incorrect'


def _rmsd_after_fit(A, B):
    """RMSD of B on A after the best rigid fit (Kabsch)."""
    A = np.asarray(A, float); B = np.asarray(B, float)
    if not len(A):
        return float('nan')
    ca, cb = A.mean(0), B.mean(0)
    H = (B - cb).T @ (A - ca)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    fitted = (B - cb) @ R.T + ca
    return float(np.sqrt(((fitted - A) ** 2).sum(axis=1).mean()))


# --------------------------------------------------------------------------------------- the run
def one_target(pid, pchain, rchain, title, kind, args, log=print):
    from rnafold3d.rnp import dock as D, protein as PR, score as S
    from rnafold3d.rnp.rnaside import RnaTarget
    path = CACHE / f'{pid}.cif'
    target = RnaTarget.from_structure(path, chain=rchain, label=f'{pid}:{rchain}')
    prot = PR.read_protein(path, chains=[pchain], name=f'{pid}:{pchain}')
    native_score = S.score(prot, target)
    cfg = D.DockConfig(exhaustiveness=args.exhaustiveness, flexible_loops=not args.rigid_loops,
                       soft_loops=not args.hard_loops, keep_poses=args.keep, refine=not args.no_refine,
                       seed=args.seed, workers=args.workers)
    t0 = time.time()
    poses, info = D.dock_conformation(target, prot, config=cfg, log=log if args.verbose else None)
    rows = []
    nat_pairs = native_contacts(prot, target)
    for k, pose in enumerate(poses):
        full, placed = D.full_result(prot, target, pose)
        q = dockq(placed, prot, target, target, native_pairs=nat_pairs)
        rows.append({'rank': k + 1, 'score': round(full['score'], 2), 'cluster_size': full['cluster_size'],
                     'buried_area': full['buried_area'], 'contacts': full['contacts'],
                     'hydrogen_bonds': full['hydrogen_bonds'], 'salt_bridges': full['salt_bridges'],
                     'single_stranded_share': full['single_stranded_share'],
                     'stem_contacts': full['stem_contacts'], 'loop_contacts': full['loop_contacts'],
                     'interface_nucleotides': full['interface_nucleotides'], **q})
    best = min(rows, key=lambda r: -r['dockq']) if rows else None
    return {'pdb': pid, 'title': title, 'kind': kind, 'protein_chain': pchain, 'rna_chain': rchain,
            'sequence': target.sequence, 'elements': ''.join('S' if e == 'stem' else '.' for e in target.elements),
            'composition': target.composition(), 'residues': prot.n_residues,
            'native': {'score': round(native_score['score'], 2), 'contacts': native_score['contacts'],
                       'buried_area': native_score['buried_area'], 'hydrogen_bonds': native_score['hydrogen_bonds'],
                       'salt_bridges': native_score['salt_bridges'],
                       'single_stranded_share': native_score['single_stranded_share']},
            'poses': rows, 'top1': rows[0] if rows else None, 'best_of_kept': best,
            'info': info, 'seconds': round(time.time() - t0, 1)}


def predict_rna(pid, sequence, out_dir, workers=4, models=5, seed=20260101, log=print):
    """Predict the RNA of a target from its sequence alone, as a user would (RCV engine)."""
    from rnafold3d.predict import predict, PredictConfig
    import shutil
    out = Path(out_dir) / pid
    if (out / 'metadata' / 'manifest.json').exists():
        return out
    if out.exists():
        shutil.rmtree(out)                 # a run that was stopped half way leaves a folder behind
    cfg = PredictConfig(n_models=models, seed=seed, workers=workers)
    log(f'  predicting {pid} ({len(sequence)} nt)…')
    predict(sequence, out, name=pid, config=cfg, log=None)
    return out


def _superpose_onto(target_model, target_native):
    """Put a predicted RNA on the experimental one by its C4' atoms; returns the rotation and shift.

    Both have the same sequence (the prediction was made from the experiment's own sequence), so the
    nucleotides correspond one to one; missing C4' atoms are skipped.
    """
    def points(target, name):
        rec = target.receptor
        res = np.asarray(rec.residue, int)
        return {int(res[a]): rec.xyz[a] for a in range(len(rec.xyz))
                if str(rec.name[a]).strip() == name}

    # C4' first, as the field measures RNA RMSD; an experimental chain with disordered sugars may have
    # too few of them (3D2S: three of five nucleotides), and then another backbone atom stands in
    pairs = None
    for name in ("C4'", "C1'", 'P', "O5'"):
        A, B = points(target_native, name), points(target_model, name)
        keys = sorted(set(A) & set(B))
        if len(keys) >= 3 and (pairs is None or len(keys) > len(pairs[2])):
            pairs = (A, B, keys)
        if pairs is not None and len(pairs[2]) >= 4:
            break
    if pairs is None:
        raise ValueError('too few backbone atoms in common to superpose the prediction on the experiment')
    A, B, keys = pairs
    P = np.array([B[k] for k in keys])
    Q = np.array([A[k] for k in keys])
    cp, cq = P.mean(0), Q.mean(0)
    H = (P - cp).T @ (Q - cq)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    rmsd = float(np.sqrt((((P - cp) @ R.T + cq - Q) ** 2).sum(axis=1).mean()))
    return R, cp, cq, rmsd, len(keys)


def one_target_predicted(pid, pchain, rchain, title, kind, args, log=print):
    """Dock the protein of the complex onto the RNA *as RCV predicts it from the sequence*.

    The question this mode exists for: of the conformations the prediction offers, which one does the
    protein bind, and how near the experimental complex does that get?
    """
    from rcv.data import load_document
    from rcv.rcvfile import doc_coords
    from rnafold3d.rnp import dock as D, protein as PR, report as RP
    from rnafold3d.rnp.rnaside import RnaTarget
    path = CACHE / f'{pid}.cif'
    native = RnaTarget.from_structure(path, chain=rchain, label=f'{pid}:{rchain}')
    prot = PR.read_protein(path, chains=[pchain], name=f'{pid}:{pchain}')
    folder = predict_rna(pid, native.sequence, Path(args.predictions), workers=args.workers,
                         models=args.models, seed=args.seed, log=log)
    doc = load_document([folder])
    coords = doc_coords(doc)
    targets = [RnaTarget.from_document(doc, coords, k) for k in range(len(doc['conformations']))]
    for k, tg in enumerate(targets):
        tg.label = f'model {k + 1}'
    cfg = D.DockConfig(exhaustiveness=args.exhaustiveness, flexible_loops=not args.rigid_loops,
                       soft_loops=not args.hard_loops, keep_poses=args.keep, refine=not args.no_refine,
                       seed=args.seed, workers=args.workers)
    t0 = time.time()
    res = D.dock_ensemble(targets, prot, config=cfg, log=log if args.verbose else None)
    nat_pairs = native_contacts(prot, native)
    rows = []
    for c in res['conformations']:
        k = c['conformation']
        tg = targets[k]
        R, cp, cq, fit_rmsd, matched = _superpose_onto(tg, native)
        moved_rna = tg.with_coordinates((tg.receptor.xyz - cp) @ R.T + cq)
        # what the best possible pose on *this* model would score: the experimental protein taken back into
        # the model's frame and forward again. A predicted RNA puts a ceiling on DockQ that no docking can
        # pass, and a result is only readable next to it.
        ceiling = dockq(prot.mapped(R.T, cq, cp).mapped(R, cp, cq), prot, moved_rna, native,
                        native_pairs=nat_pairs)
        for rank, pose in enumerate(c['poses'][:3]):
            placed = D._place(prot, pose['rotation'], pose['centroid'])
            moved_prot = placed.mapped(R, cp, cq)
            q = dockq(moved_prot, prot, moved_rna, native, native_pairs=nat_pairs)
            rows.append({'conformation': k + 1, 'rank': rank + 1, 'score': round(pose['score'], 2),
                         'cluster_size': pose['cluster_size'], 'fit_rmsd': round(fit_rmsd, 2),
                         'matched': matched, 'single_stranded_share': pose['single_stranded_share'],
                         'ceiling': ceiling['dockq'], 'ceiling_fnat': ceiling['fnat'], **q})
    rows.sort(key=lambda r: (r['conformation'], r['rank']))
    best_conf = res['best_conformation']
    top = next((r for r in rows if r['conformation'] == best_conf + 1 and r['rank'] == 1), None)
    best_any = max(rows, key=lambda r: r['dockq']) if rows else None
    fp = RP.footprint(res['conformations'][best_conf]['poses'], native.n)
    native_site = sorted({b for _a, b in nat_pairs})
    mapped = RP.mapping(fp, native.sequence, expected=native_site)
    return {'pdb': pid, 'title': title, 'kind': kind, 'mode': 'predicted',
            'sequence': native.sequence, 'residues': prot.n_residues,
            'conformations': len(targets),
            'chosen_conformation': best_conf + 1,
            'ceiling': next((r['ceiling'] for r in rows if r['conformation'] == best_conf + 1), None),
            'chosen_is_model_1': bool(best_conf == 0),
            'rmsd_of_chosen_to_experiment': next((r['fit_rmsd'] for r in rows
                                                  if r['conformation'] == best_conf + 1), None),
            'best_rmsd_available': min((r['fit_rmsd'] for r in rows), default=None),
            'best_ceiling_available': max((r['ceiling'] for r in rows), default=None),
            'mapping_score_vs_native_site': mapped.get('mapping_score'),
            'poses': rows, 'top1': top, 'best_of_kept': best_any,
            'elements': ''.join('S' if e == 'stem' else '.' for e in targets[best_conf].elements),
            'seconds': round(time.time() - t0, 1)}


def run(args, log=print):
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    only = {s.strip().upper() for s in (args.only or '').split(',') if s.strip()}
    for pid, pchain, rchain, title, kind in TARGETS:
        if only and pid not in only:
            continue
        dest = out_dir / f'{pid}.json'
        if dest.exists() and not args.force:
            log(f'{pid}: done')
            continue
        log(f'{pid} {title}')
        try:
            fn = one_target_predicted if args.mode == 'predicted' else one_target
            res = fn(pid, pchain, rchain, title, kind, args, log=log)
        except Exception as e:                                  # one awkward entry must not stop the set
            log(f'  failed: {e}')
            if args.debug:
                raise
            continue
        dest.write_text(json.dumps(res, indent=1))
        t1 = res['top1'] or {'dockq': float('nan'), 'capri': '-', 'fnat': float('nan'), 'lrmsd': float('nan')}
        extra = ''
        if res.get('mode') == 'predicted':
            extra = (f"; conformation {res['chosen_conformation']} of {res['conformations']} chosen "
                     f"(RNA {res['rmsd_of_chosen_to_experiment']} A from the experiment), site F1 "
                     f"{res['mapping_score_vs_native_site']}, ceiling {res.get('ceiling')}")
        log(f"  top1 DockQ {t1['dockq']} ({t1['capri']}), fnat {t1['fnat']}, L-RMSD {t1['lrmsd']} A; "
            f"best of {len(res['poses'])}: {res['best_of_kept']['dockq']}{extra} - {res['seconds']} s")


def report(args, log=print):
    runs = Path(args.runs)
    rows = [json.loads(p.read_text()) for p in sorted(runs.glob('*.json')) if p.name != 'summary.json']
    if not rows:
        log('no results')
        return
    predicted = any(r.get('mode') == 'predicted' for r in rows)
    log(f'{"PDB":6s} {"kind":14s} {"nt":>3s} {"res":>4s}  top1 DockQ  class       fnat  iRMS  LRMS   best  rank  s'
        + ('   conf  RNA RMSD  site F1  ceiling' if predicted else ''))
    out = []
    for r in rows:
        t1 = r['top1'] or {'dockq': float('nan'), 'capri': '-', 'fnat': float('nan'),
                           'irmsd': float('nan'), 'lrmsd': float('nan')}
        best = r['best_of_kept'] or t1
        rank = next((p['rank'] for p in r['poses'] if p['dockq'] >= 0.23), None)
        tail = ''
        if r.get('mode') == 'predicted':
            tail = (f"   {r['chosen_conformation']}/{r['conformations']}  "
                    f"{r['rmsd_of_chosen_to_experiment']:8.1f}  {r['mapping_score_vs_native_site']:7.2f}"
                    f"  {(r.get('ceiling') if r.get('ceiling') is not None else float('nan')):7.2f}")
        log(f"{r['pdb']:6s} {r['kind']:14s} {len(r['sequence']):3d} {r['residues']:4d}  "
            f"{t1['dockq']:10.3f}  {t1['capri']:10s} {t1['fnat']:5.2f} {t1['irmsd']:5.1f} {t1['lrmsd']:6.1f} "
            f"{best['dockq']:6.3f} {str(rank):>5s} {r['seconds']:5.0f}" + tail)
        out.append({'pdb': r['pdb'], 'kind': r['kind'], 'top1': t1['dockq'], 'class': t1['capri'],
                    'best': best['dockq'], 'first_acceptable_rank': rank, 'seconds': r['seconds'],
                    **({'chosen_conformation': r['chosen_conformation'], 'conformations': r['conformations'],
                        'rna_rmsd': r['rmsd_of_chosen_to_experiment'],
                        'site_f1': r['mapping_score_vs_native_site']} if r.get('mode') == 'predicted' else {})})
    ok1 = sum(1 for o in out if o['top1'] >= 0.23)
    okN = sum(1 for o in out if o['best'] >= 0.23)
    med = sum(1 for o in out if o['top1'] >= 0.49)
    log(f'\n{len(out)} targets: acceptable or better at rank 1: {ok1}; among the kept poses: {okN}; '
        f'medium or better at rank 1: {med}')
    for kind in sorted({o['kind'] for o in out}):
        part = [o for o in out if o['kind'] == kind]
        log(f'  {kind:14s} n={len(part):2d}  rank 1 ok {sum(1 for o in part if o["top1"] >= 0.23)}  '
            f'any ok {sum(1 for o in part if o["best"] >= 0.23)}  '
            f'median top1 DockQ {np.median([o["top1"] for o in part]):.3f}')
    summary = {'created': time.strftime('%Y-%m-%d %H:%M'), 'targets': out,
               'acceptable_rank1': ok1, 'acceptable_any': okN, 'medium_rank1': med}
    (runs / 'summary.json').write_text(json.dumps(summary, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('fetch'); s.set_defaults(func=fetch)
    s = sub.add_parser('run')
    s.add_argument('--out', default=str(RUNS / 'bound'))
    s.add_argument('--mode', default='bound', choices=('bound', 'predicted'))
    s.add_argument('--predictions', default=str(RUNS / 'predicted_rna'),
                   help='where the RCV predictions of the RNAs are kept (mode predicted)')
    s.add_argument('--models', type=int, default=5, help='conformations to predict per RNA')
    s.add_argument('--exhaustiveness', default='standard')
    s.add_argument('--keep', type=int, default=10)
    s.add_argument('--only', default='')
    s.add_argument('--seed', type=int, default=20260101)
    s.add_argument('--workers', type=int, default=1)
    s.add_argument('--rigid-loops', action='store_true', dest='rigid_loops',
                   help='do not re-sample the loops after docking (ablation)')
    s.add_argument('--hard-loops', action='store_true', dest='hard_loops',
                   help='treat loops as rigid as stems in the search (ablation)')
    s.add_argument('--no-refine', action='store_true', dest='no_refine')
    s.add_argument('--force', action='store_true')
    s.add_argument('--verbose', action='store_true')
    s.add_argument('--debug', action='store_true')
    s.set_defaults(func=run)
    s = sub.add_parser('report')
    s.add_argument('--runs', default=str(RUNS / 'bound'))
    s.set_defaults(func=report)
    a = ap.parse_args()
    a.func(a)


if __name__ == '__main__':
    main()
