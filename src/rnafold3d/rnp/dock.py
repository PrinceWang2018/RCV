"""The pipeline: a protein against every conformation of an RNA ensemble.

    1. **Global search** of one conformation (`fftdock`): every orientation of the protein, every position,
       with a soft interior for loops and a hard one for stems.
    2. **Rescoring from the atoms** of the best placements (`score`): a grid of 1 A cannot tell a hydrogen
       bond from a near miss, so the grid only proposes.
    3. **Clustering** of what survives, by the movement of the protein between two placements. A cluster of
       many placements is the sign that a region of the surface is preferred; a single deep score is not.
    4. **Refinement** of the best of each cluster: the protein is moved in small steps against the exact
       score, and - this is the part an RNA needs and a protein-protein program does not have - the loop
       and single-stranded nucleotides it touches are re-sampled in torsion space while the stems stay
       exactly as they are (`flexloop`).
    5. The same for **every conformation of the ensemble**, which is what turns a docking run into an
       answer about the RNA: which of the shapes the RNA can take is the one the protein binds.

Everything is deterministic for a given seed and set of parameters.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field, asdict

import numpy as np

from . import fftdock, potential as KB, score as S

EXHAUSTIVENESS = {
    #                rotations, kept per rotation, starts refined, poses kept after clustering
    'quick': (900, 3, 60, 10),
    'standard': (2600, 4, 180, 16),
    'thorough': (6000, 5, 400, 30),
}
SOFT_REPULSION = 0.25        # the first refinement pass lets the two molecules overlap: see `refine_pose`


@dataclass
class DockConfig:
    """What a run does. `site` restrains the answer to poses that touch those nucleotides (0-based)."""
    exhaustiveness: str = 'standard'
    spacing: float = 1.0
    elec_weight: float = fftdock.ELEC_WEIGHT
    cluster_rmsd: float = 5.0
    keep_poses: int = 10
    refine: bool = True
    flexible_loops: bool = True
    loop_steps: int = 120
    site: tuple = ()
    seed: int = 20260101
    workers: int = 1
    soft_loops: bool = True
    rotations: int = 0                   # 0: from the exhaustiveness
    rescore: int = 0
    refine_count: int = 0

    def plan(self):
        n_rot, keep, rescore, refine = EXHAUSTIVENESS.get(self.exhaustiveness, EXHAUSTIVENESS['standard'])
        return (self.rotations or n_rot, keep, self.rescore or rescore, self.refine_count or refine)


def _place(prot, rotation, centroid):
    """The protein rotated about its own centre and moved so that its centre lands on `centroid`."""
    return prot.moved(rotation, np.asarray(centroid, float) - prot.centre())


def _ca_points(prot):
    """One point per residue (the side-chain centroid): what the clustering measures."""
    return prot.res_centre


def cluster_poses(poses, points, cutoff=5.0, limit=None):
    """Group placements whose protein sits in the same place; the best of each group leads it.

    The distance between two placements is the RMSD of the protein's residue points, which is the measure
    docking benchmarks call L-RMSD. The list must be sorted, best first.
    """
    clusters = []
    for p in poses:
        xyz = points(p)
        for c in clusters:
            d = np.sqrt(((xyz - c['xyz']) ** 2).sum(axis=1).mean())
            if d <= cutoff:
                c['members'].append(p)
                break
        else:
            # past the limit the list stops growing, but the placements still join the groups they
            # belong to: the size of a group is what says how often the search found that site
            if not limit or len(clusters) < limit:
                clusters.append({'lead': p, 'xyz': xyz, 'members': [p]})
    return clusters


def refine_pose(prot, target, rotation, centroid, weights=None, table=None, steps=60, seed=0,
                step_translation=1.0, step_rotation=6.0, soft_loops=True, soft_first=True):
    """Small rigid-body moves against the exact score, keeping what improves it.

    The grid search places the protein to the nearest sampled orientation, which is 10-20 degrees out, and
    at 15 degrees out the exact score of a correct pose is already a wall of overlap. So the first pass
    runs with a quarter of the overlap penalty - the two molecules may interpenetrate while the pose turns
    into place - and the second pass, from where the first ended, runs with the full one. Without this the
    search throws away the right answer because it arrives slightly crooked.
    """
    best_R = np.asarray(rotation, float)
    best_t = np.asarray(centroid, float)
    passes = ((dict(weights or {}, repulsion=S.WEIGHTS['repulsion'] * SOFT_REPULSION), steps // 2),
              (weights, steps - steps // 2)) if soft_first else ((weights, steps),)
    best = None
    placed = _place(prot, best_R, best_t)
    for w, n in passes:
        rng = np.random.default_rng(seed)
        best = S.score(placed, target, weights=w, table=table, soft_loops=soft_loops,
                       descriptors=False)['score']
        for k in range(n):
            scale = 1.0 - 0.7 * k / max(n - 1, 1)
            axis = rng.normal(size=3)
            axis /= np.linalg.norm(axis) or 1.0
            ang = np.radians(rng.normal(0, step_rotation * scale))
            K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
            dR = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)
            R = dR @ best_R
            t = best_t + rng.normal(0, step_translation * scale, 3)
            cand = _place(prot, R, t)
            v = S.score(cand, target, weights=w, table=table, soft_loops=soft_loops, descriptors=False)['score']
            if v < best:
                best, best_R, best_t, placed = v, R, t, cand
    return best, best_R, best_t, placed


_WORK = {}


def _scan_chunk(args):
    """One worker's share of the orientations (the grid and the molecules come from the fork)."""
    lo, hi = args
    grid, prot, keep, elec = _WORK['grid'], _WORK['prot'], _WORK['keep'], _WORK['elec']
    out = []
    for R in _WORK['rots'][lo:hi]:
        for s, shift in grid.scan_rotation(prot, R, keep=keep, elec_weight=elec):
            out.append((s, R, grid.translation_of(shift)))
    return out


def _refine_chunk(args):
    lo, hi = args
    prot, target, cfg, weights, table = _WORK['prot'], _WORK['target'], _WORK['cfg'], _WORK['weights'], _WORK['table']
    out = []
    for i in range(lo, hi):
        start = _WORK['starts'][i]
        sc, R, t, _ = refine_pose(prot, target, start['rotation'], start['centroid'], weights=weights,
                                  table=table, seed=cfg.seed + i, soft_loops=cfg.soft_loops)
        out.append({'score': sc, 'grid_score': start['grid_score'], 'rotation': R, 'centroid': t})
    return out


def _run_chunks(fn, n, workers, chunk):
    bounds = [(k, min(k + chunk, n)) for k in range(0, n, chunk)]
    if workers <= 1 or len(bounds) < 2:
        return [r for b in bounds for r in fn(b)]
    import multiprocessing as mp
    ctx = mp.get_context('fork') if hasattr(mp, 'get_context') and 'fork' in mp.get_all_start_methods() else mp
    with ctx.Pool(processes=min(workers, len(bounds))) as pool:
        return [r for part in pool.map(fn, bounds) for r in part]


def dock_conformation(target, prot, config=None, weights=None, progress=None, table=None, log=None):
    """Dock the protein against one conformation. Returns the kept poses, best first.

    The order is: grid search, group the placements that sit in the same place, refine the best of each
    group against the exact score (soft first, then hard), group what comes out, and rank by score. The
    refinement is before the ranking and not after it, because a placement from a grid is 10-20 degrees
    out and the exact score of a correct pose that arrives crooked is worse than that of a wrong pose
    that happens to fit the grid.
    """
    cfg = config or DockConfig()
    table = table if table is not None else KB.load()
    n_rot, keep_per, n_starts, n_keep = cfg.plan()
    rots = fftdock.rotations(n_rot)
    t0 = time.time()
    extent = 0.5 * float(np.linalg.norm(prot.xyz.max(0) - prot.xyz.min(0))) if len(prot.xyz) else 10.0
    grid = fftdock.DockingGrid(target, protein_extent=extent, spacing=cfg.spacing)
    _WORK.update({'grid': grid, 'prot': prot, 'target': target, 'cfg': cfg, 'weights': weights,
                  'table': table, 'rots': rots, 'keep': keep_per, 'elec': cfg.elec_weight})
    raw = _run_chunks(_scan_chunk, len(rots), cfg.workers, max(10, len(rots) // max(cfg.workers * 4, 1)))
    raw.sort(key=lambda r: r[0])
    t_scan = time.time() - t0
    if progress:
        progress('search', len(rots), len(rots))
    if log:
        log(f'    grid scan: {len(raw)} placements from {n_rot} orientations in {t_scan:.0f} s')
    # the starts: the best placements, thinned so that two starts are never the same place
    site = set(int(x) for x in cfg.site) if cfg.site else None
    starts, taken = [], []
    for gs, R, t in raw:
        if site is not None:
            placed = _place(prot, R, t)
            res_nt, _ = S.contacts_of(placed, target, distance=6.0)
            if not {b for _, b in res_nt} & site:
                continue
        c = np.asarray(t, float)
        if any(np.linalg.norm(c - x) < 3.0 for x in taken[-200:]):
            continue
        taken.append(c)
        starts.append({'grid_score': float(gs), 'rotation': R, 'centroid': c})
        if len(starts) >= n_starts:
            break
    if not starts:
        return [], {'placements': len(raw), 'seconds': round(time.time() - t0, 1), 'starts': 0}
    _WORK['starts'] = starts
    if cfg.refine:
        refined = _run_chunks(_refine_chunk, len(starts), cfg.workers,
                              max(4, len(starts) // max(cfg.workers * 2, 1)))
    else:
        refined = [{'score': S.score(_place(prot, s['rotation'], s['centroid']), target, weights=weights,
                                     table=table, soft_loops=cfg.soft_loops, descriptors=False)['score'],
                    'grid_score': s['grid_score'], 'rotation': s['rotation'], 'centroid': s['centroid']}
                   for s in starts]
    if progress:
        progress('refine', len(starts), len(starts))
    refined.sort(key=lambda r: r['score'])
    points = lambda rec: _place(prot, rec['rotation'], rec['centroid']).res_centre
    clusters = cluster_poses(refined, points, cutoff=cfg.cluster_rmsd, limit=max(n_keep, cfg.keep_poses))
    out = []
    for ci, c in enumerate(clusters):
        lead = c['lead']
        out.append({'score': lead['score'], 'grid_score': lead['grid_score'], 'rotation': lead['rotation'],
                    'centroid': lead['centroid'], 'cluster_size': len(c['members']), 'cluster': ci})
    out.sort(key=lambda r: r['score'])
    info = {'placements': len(raw), 'starts': len(starts), 'clusters': len(clusters),
            'seconds': round(time.time() - t0, 1), 'scan_seconds': round(t_scan, 1),
            'grid_shape': list(grid.shape), 'rotations': n_rot}
    return out[:cfg.keep_poses], info


def full_result(prot, target, pose, weights=None, table=None, soft_loops=True, flexible=None):
    """Everything that is reported about one pose: the score, the terms, the interface, the split."""
    placed = _place(prot, pose['rotation'], pose['centroid'])
    full = S.score(placed, target, weights=weights, table=table, soft_loops=soft_loops)
    full['split'] = S.split_score(placed, target, weights=weights, table=table)
    full['cluster_size'] = pose.get('cluster_size', 1)
    full['grid_score'] = pose.get('grid_score')
    full['rotation'] = np.asarray(pose['rotation'], float).tolist()
    full['centroid'] = np.asarray(pose['centroid'], float).tolist()
    if flexible is not None:
        full['loop_refinement'] = flexible
    return full, placed


def dock_ensemble(targets, prot, config=None, weights=None, progress=None, log=None):
    """Dock the protein against every conformation given, and say which one binds best.

    `targets` is a list of `RnaTarget`, one per conformation (in the ensemble's own order, so that index 0
    is the conformation the prediction ranked first).
    """
    cfg = config or DockConfig()
    table = KB.load()
    results = []
    for i, target in enumerate(targets):
        if log:
            log(f'  conformation {i + 1}/{len(targets)}'
                + (f' ({target.label})' if target.label else ''))
        poses, info = dock_conformation(target, prot, config=cfg, weights=weights, table=table,
                                        progress=(lambda st, d, t, i=i: progress(i, st, d, t)) if progress else None,
                                        log=log)
        detailed = []
        for p in poses:
            full, placed = full_result(prot, target, p, weights=weights, table=table,
                                       soft_loops=cfg.soft_loops)
            if cfg.flexible_loops and cfg.refine and len(detailed) < 3:
                from .flexloop import relax_interface
                moved, note = relax_interface(placed, target, full, weights=weights, table=table,
                                              steps=cfg.loop_steps, seed=cfg.seed + 17 * i + len(detailed))
                if moved is not None:
                    full2, _ = full_result(prot, moved, p, weights=weights, table=table,
                                           soft_loops=cfg.soft_loops, flexible=note)
                    if full2['score'] < full['score']:
                        full = full2
                        full['refined_target'] = moved
            detailed.append(full)
        detailed.sort(key=lambda r: r['score'])
        results.append({'conformation': i, 'label': target.label, 'poses': detailed, 'info': info,
                        'best': detailed[0]['score'] if detailed else None,
                        'composition': target.composition()})
    order = [r['conformation'] for r in sorted(results, key=lambda r: (r['best'] is None, r['best']))]
    return {'conformations': results, 'order': order, 'best_conformation': order[0] if order else None,
            'config': {k: (list(v) if isinstance(v, tuple) else v) for k, v in asdict(cfg).items()},
            'potential': KB.describe(table)}
