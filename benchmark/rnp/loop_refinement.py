"""Measure the docking loop refiner on the splicing-factor benchmark.

Run the same command in both source trees. The optional predictions directory contains the
cached RCV ensembles created by dock_benchmark.py in predicted mode.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from dock_benchmark import CACHE, TARGETS, _superpose_onto, dockq


def closure_trials(target, rng, trials, tolerance):
    from rnafold3d.rnp.flexloop import MAX_SEGMENT, Mover, close_loop

    rec = target.receptor
    atoms = {(int(nt), name): i for i, (nt, name) in enumerate(zip(rec.residue, rec.name))}
    rows = []
    options = {} if tolerance is None else {'tol': tolerance}
    for segment in target.segments:
        end = segment['end']
        if segment['start'] == 0 or end == target.n - 1 or len(segment['residues']) > MAX_SEGMENT:
            continue
        mover = Mover(target, segment)
        anchors = mover.closure_atoms()
        if len(mover.torsions) < 2 or not len(anchors):
            continue
        reference = target.xyz[anchors]
        oxygen = atoms.get((end, "O3'"))
        phosphorus = atoms.get((end + 1, 'P'))
        for _ in range(trials):
            angles = np.zeros(len(mover.torsions))
            turned = rng.choice(len(angles), min(2, len(angles) - 1), replace=False)
            angles[turned] = np.radians(rng.normal(0, 12, len(turned)))
            moved = mover.apply(target.xyz, angles)
            t0 = perf_counter()
            closed, _ = close_loop(mover, moved, reference, anchors, frozen=turned, **options)
            seconds = perf_counter() - t0
            distances = np.linalg.norm(closed[anchors] - reference, axis=1)
            # Pin the downstream residue exactly as an exported pose does, then
            # compare the length of the bond across the junction to its input length.
            error = None
            if oxygen is not None and phosphorus is not None:
                fixed_p = target.xyz[phosphorus]
                error = abs(np.linalg.norm(closed[oxygen] - fixed_p)
                            - np.linalg.norm(target.xyz[oxygen] - fixed_p))
            rows.append((float(np.sqrt(np.mean(distances ** 2))), float(distances.max()), error, seconds))
    return rows


def summarize(rows):
    bonds = [bond for _, _, bond, _ in rows if bond is not None]
    return {
        'trials': len(rows),
        'all_anchors_within_0.05_A': sum(maximum <= 0.05 for _, maximum, _, _ in rows),
        'median_anchor_rmsd_A': float(np.median([r[0] for r in rows])) if rows else None,
        'median_junction_bond_error_A': float(np.median(bonds)) if bonds else None,
        'closure_seconds': sum(r[3] for r in rows),
    }


def predicted_targets(path):
    from rcv.data import load_document
    from rcv.rcvfile import doc_coords
    from rnafold3d.rnp.rnaside import RnaTarget

    doc = load_document([path])
    coords = doc_coords(doc)
    return [RnaTarget.from_document(doc, coords, i) for i in range(min(2, len(coords)))]


def measure_docking(targets, native, protein, config, predicted):
    from rnafold3d.rnp.dock import _place, dock_ensemble

    t0 = perf_counter()
    result = dock_ensemble(targets, protein, config)
    elapsed = perf_counter() - t0
    index = result['best_conformation']
    poses = result['conformations'][index]['poses']
    qualities = []
    target = targets[index]
    rec = target.receptor
    atoms = {(int(nt), name): i for i, (nt, name) in enumerate(zip(rec.residue, rec.name))}
    bonds = [(a, atoms[nt + 1, 'P']) for (nt, name), a in atoms.items()
             if name == "O3'" and (nt + 1, 'P') in atoms]
    oxygen, phosphorus = np.asarray(bonds, int).reshape(-1, 2).T
    original_lengths = np.linalg.norm(target.xyz[oxygen] - target.xyz[phosphorus], axis=1)
    max_bond_error = 0.0
    for pose in poses:
        rna = pose.get('refined_target', target)
        lengths = np.linalg.norm(rna.xyz[oxygen] - rna.xyz[phosphorus], axis=1)
        max_bond_error = max(max_bond_error, float(np.max(np.abs(lengths - original_lengths), initial=0)))
        placed = _place(protein, pose['rotation'], pose['centroid'])
        if predicted:
            rotation, origin, destination, _, _ = _superpose_onto(rna, native)
            placed = placed.mapped(rotation, origin, destination)
            rna = rna.with_coordinates((rna.xyz - origin) @ rotation.T + destination)
        qualities.append(dockq(placed, protein, rna, native)['dockq'])
    return {'conformation': index + 1, 'top1_DockQ': qualities[0] if qualities else None,
            'best_kept_DockQ': max(qualities, default=None), 'max_junction_bond_error_A': max_bond_error,
            'seconds': elapsed}


def main():
    from rnafold3d.rnp import protein
    from rnafold3d.rnp.dock import DockConfig
    from rnafold3d.rnp.rnaside import RnaTarget

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('closure', 'bound', 'ensemble'))
    parser.add_argument('--complexes', type=Path, default=CACHE)
    parser.add_argument('--predictions', type=Path)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--only', choices=[row[0] for row in TARGETS], help='run a single benchmark complex')
    parser.add_argument('--standard-search', action='store_true',
                        help='use the full standard search for the two-model ensemble check')
    parser.add_argument('--trials', type=int, default=12)
    parser.add_argument('--tolerance', type=float, help='override the default anchor RMSD tolerance (Å)')
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.mode == 'ensemble' and args.predictions is None:
        parser.error('ensemble mode requires --predictions')
    if args.trials < 1:
        parser.error('--trials must be positive')
    seed = args.seed if args.seed is not None else (20260101 if args.mode == 'bound' else 90431)
    rng = np.random.default_rng(seed)
    config = DockConfig(seed=seed, workers=args.workers)
    if args.mode == 'ensemble' and not args.standard_search:
        config = DockConfig(exhaustiveness='quick', rotations=64, rescore=16, keep_poses=3,
                            seed=seed, workers=args.workers)
    results, all_trials = {}, []
    for pid, protein_chain, rna_chain, _, kind in TARGETS:
        if args.only and pid != args.only:
            continue
        if args.mode != 'bound' and kind != 'stem-loop':
            continue
        path = args.complexes / f'{pid}.cif'
        native = RnaTarget.from_structure(path, chain=rna_chain)
        models = predicted_targets(args.predictions / pid) if args.predictions and args.mode != 'bound' else []
        if args.mode == 'closure':
            geometries = [native] + models[:1]
            rows = [row for target in geometries for row in closure_trials(target, rng, args.trials, args.tolerance)]
            results[pid] = summarize(rows)
            all_trials.extend(rows)
        else:
            partner = protein.read_protein(path, chains=[protein_chain])
            results[pid] = measure_docking(models or [native], native, partner, config, bool(models))
    report = {'mode': args.mode, 'seed': seed, 'targets': results}
    if args.mode == 'closure':
        report['tolerance_A'] = args.tolerance
        report['overall'] = summarize(all_trials)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
