"""Template-selection benchmark: leave-one-out over the built-in structure library (no 3D modelling).

Every library chain released on or after --since (40-250 nt) is a query; templates are limited to chains
released before it (its own entry excluded). For every hit the benchmark computes what the template is
worth: the TM-score-like agreement between the template's C4' atoms and the query's own experimental C4'
atoms over the aligned residues, normalised by the query length (unaligned residues count as zero). This
measures the search and ranking rules on hundreds of RNAs in minutes, independent of CASP16.

    python benchmark/template_selection.py run --out benchmark/runs/template_selection/v074.json
    python benchmark/template_selection.py report benchmark/runs/template_selection/v074.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))

SEARCH = {}          # extra arguments of templates.search (set by --collinear)
FAMILY = {}          # {query chain index: alignments of benchmark/rfam_bridge.py library} (set by --family)
GIVEN = {}           # PredictConfig fields of the family search (set by --below)
FEATURES = ('pdb', 'chain', 'evalue', 'identity', 'coverage', 'pairs_mapped', 'pairs_compatible', 'template_pairs',
            'found_by', 'resolution', 'method', 'template_length', 'consensus', 'rank_score')


def tm_aligned(A, B, L):
    """TM-score of two matched C4' sets after weighted superposition, normalised by L."""
    if len(A) < 5:
        return 0.0
    d0 = max(0.5, 0.6 * (max(L, 13) - 0.5) ** 0.5 - 2.5)          # RNA d0 of US-align
    w = np.ones(len(A))
    best = 0.0
    for _ in range(12):
        a0 = (A * w[:, None]).sum(0) / w.sum()
        b0 = (B * w[:, None]).sum(0) / w.sum()
        u, _s, vt = np.linalg.svd(((A - a0) * w[:, None]).T @ (B - b0))
        R = u @ np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))]) @ vt
        d = np.linalg.norm((A - a0) @ R - (B - b0), axis=1)
        w = 1.0 / (1.0 + (d / d0) ** 2)
        best = max(best, float(w.sum() / L))
    return best


def one(k):
    from rnafold3d import templates as T
    lib = T.load_library()
    m = lib.meta[k]
    q = lib.chain_seq(k)
    if set(q) - set('ACGU'):
        return None
    X = lib.chain_xyz(k)
    allowed = lib.allowed(m['release'], (m['pdb'],))
    scan = np.where(allowed, T.sw_scan(q, lib), -1)
    profile = T.pair_profile(q)
    out = {'query': f"{m['pdb']}_{m['chain']}", 'length': len(q), 'release': m['release'], 'title': m['title'][:60]}
    for label, structure in (('sequence', False), ('structure', True)):
        hits = T.search(q, lib, cutoff=m['release'], exclude=(m['pdb'],), max_hits=8, scan=scan,
                        structure=structure, profile=profile, **SEARCH)
        hits = T.rank_templates(q, hits, lib, n=len(hits)) if hits else []
        rows = []
        truth = {(min(int(x), int(y)), max(int(x), int(y))) for x, y in lib.chain_pairs(k)}
        for rank, h in enumerate(hits):
            Y = lib.chain_xyz(h['chain_index'])
            aln = [(a, b) for a, b in h['aligned'] if not np.isnan(X[a, 0])]
            tm = tm_aligned(np.array([X[a] for a, _ in aln]), np.array([Y[b] for _, b in aln]), len(q)) if aln else 0.0
            row = {**{f: h.get(f) for f in FEATURES}, 'tm': round(tm, 4), 'rearranged': h.get('rearranged', 0)}
            if rank == 0 and structure and truth:
                # the 2D the engine would build from this template, against the experimental pairs of the query:
                # as it is (residues that lost their template pair forced unpaired) and with those residues released
                for name, comp, rel in (('f1', False, False), ('f1_complete', True, False), ('f1_release', False, True),
                                        ('f1_both', True, True)):
                    hy = T.hypothesis(q, h, lib, release=rel, complete=comp)
                    got = {tuple(sorted(p)) for p in hy['pairs']} | {tuple(sorted(p)) for p in hy['restraints']}
                    tp = len(got & truth)
                    row[name] = round(2 * tp / (len(got) + len(truth)), 4) if got else 0.0
                    row[name + '_ppv'] = round(tp / len(got), 4) if got else 0.0
            rows.append(row)
        out[label] = rows
        if structure and FAMILY:
            # the same search with the alignments of a covariance model of the query's family beside it
            from rnafold3d.predict import PredictConfig, given_alignments
            given = FAMILY.get(str(k)) or []
            fam = hits
            if given:
                cfg = PredictConfig(template_cutoff=m['release'], template_exclude=(m['pdb'],),
                                    template_alignments=tuple(given), **GIVEN)
                fam = given_alignments(q, cfg, lib, list(hits), lambda _msg: None)
                fam = T.rank_templates(q, fam, lib, n=len(fam)) if fam else []
            rows = []
            for h in fam:
                Y = lib.chain_xyz(h['chain_index'])
                aln = [(a, b) for a, b in h['aligned'] if not np.isnan(X[a, 0])]
                tm = tm_aligned(np.array([X[a] for a, _ in aln]), np.array([Y[b] for _, b in aln]), len(q)) if aln else 0.0
                rows.append({**{f: h.get(f) for f in FEATURES}, 'tm': round(tm, 4), 'rearranged': h.get('rearranged', 0)})
            out['family'] = rows
            out['family_given'] = len(given)
    return out


def cmd_run(a):
    import multiprocessing as mp
    from rnafold3d import templates as T
    from rnafold3d.templates import load_library
    if a.collinear:
        SEARCH['rearranged'] = False
    for kv in filter(None, (a.set or '').split(',')):     # switches of rnafold3d.templates, e.g. SNAP_HELICES=1
        k, v = kv.split('=', 1)
        cur = getattr(T, k)
        setattr(T, k, bool(int(v)) if isinstance(cur, bool) else type(cur)(v))
        print(f'templates.{k} = {getattr(T, k)!r}', flush=True)
    if a.below is not None:
        GIVEN['template_alignments_below'] = a.below
    if a.family:
        FAMILY.update(json.loads(Path(a.family).read_text()))
        print(f'{len(FAMILY)} queries with family alignments', flush=True)
    lib = load_library()
    ks = [k for k, m in enumerate(lib.meta) if (m['release'] or '') >= a.since and a.min_len <= m['length'] <= a.max_len
          and np.isnan(lib.chain_xyz(k)[:, 0]).mean() < 0.2]
    if a.limit:
        ks = ks[::max(1, len(ks) // a.limit)]
    print(f'{len(ks)} queries', flush=True)
    with mp.get_context('fork').Pool(a.workers) as pool:
        rows = [r for r in pool.imap(one, ks, chunksize=4) if r]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({'since': a.since, 'library': lib.version, 'queries': rows}))
    print('wrote', a.out)
    summary(rows)


def summary(rows, key=None):
    """Mean value of the first-ranked template and of the best hit; queries without a hit count as 0."""
    n = len(rows)
    print(f"{'search':10s} {'with hit':>9s} {'top-1 TM':>9s} {'best TM':>8s} {'top-1 TM (hit)':>15s} {'top-1 >= 0.45':>14s}")
    for label in ('sequence', 'structure') + (('family',) if rows and 'family' in rows[0] else ()):
        top, best, hit = [], [], 0
        for r in rows:
            h = r[label]
            if key and h:
                h = sorted(h, key=key)
            hit += bool(h)
            top.append(h[0]['tm'] if h else 0.0)
            best.append(max(x['tm'] for x in h) if h else 0.0)
        wh = [t for t, r in zip(top, rows) if r[label]]
        print(f"{label:10s} {hit:5d}/{n:<4d} {np.mean(top):9.3f} {np.mean(best):8.3f} {np.mean(wh) if wh else 0:15.3f} "
              f"{sum(t >= 0.45 for t in top):9d}")


def paired(rows, a='structure', b='family', n_boot=20000, seed=1):
    """Value of the first-ranked template under two searches, query by query."""
    rng = np.random.default_rng(seed)

    def top(r, label):
        return r[label][0]['tm'] if r[label] else 0.0

    def first(r, label):
        return (r[label][0]['pdb'], r[label][0]['chain'], r[label][0]['found_by']) if r[label] else None
    sets = {'all queries': rows,
            'queries in a family with a structure': [r for r in rows if r.get('family_given')],
            'first template or its alignment changed': [r for r in rows if first(r, a) != first(r, b)],
            'no template before': [r for r in rows if not r[a] and r[b]]}
    for name, rs in sets.items():
        if not rs:
            continue
        x = np.array([top(r, a) for r in rs])
        y = np.array([top(r, b) for r in rs])
        d = y - x
        boot = np.sort(d[rng.integers(0, len(d), (n_boot, len(d)))].mean(axis=1))
        print(f"{name} ({len(rs)}): {x.mean():.3f} -> {y.mean():.3f} ({d.mean():+.3f}, 95% interval "
              f"{boot[int(0.025 * n_boot)]:+.3f} to {boot[int(0.975 * n_boot)]:+.3f}; {int((d > 0.02).sum())} better, "
              f"{int((d < -0.02).sum())} worse); first template worth >= 0.45: {int((x >= 0.45).sum())} -> {int((y >= 0.45).sum())}")


def cmd_report(a):
    for f in a.files:
        d = json.loads(Path(f).read_text())
        print(f, d['library'], 'since', d['since'])
        summary(d['queries'])
        if d['queries'] and 'family' in d['queries'][0]:
            paired(d['queries'])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('--since', default='2021-01-01')
    r.add_argument('--min-len', type=int, default=40)
    r.add_argument('--max-len', type=int, default=250)
    r.add_argument('--limit', type=int, default=0, help='use about this many queries (evenly spaced)')
    r.add_argument('--workers', type=int, default=14)
    r.add_argument('--set', default='', help='switches of rnafold3d.templates, NAME=value,... (e.g. SNAP_HELICES=1)')
    r.add_argument('--collinear', action='store_true', help='search(rearranged=False): as engine 2.5.0')
    r.add_argument('--family', default='', help='library_alignments.json of benchmark/rfam_bridge.py: a third search, '
                   'the structure search with the alignments of covariance models beside it')
    r.add_argument('--below', type=float, default=None, help='--family: PredictConfig.template_alignments_below '
                   '(default: the engine setting; 1.01 = always)')
    r.add_argument('--out', default=str(ROOT / 'benchmark' / 'runs' / 'template_selection' / 'run.json'))
    r.set_defaults(fn=cmd_run)
    p = sub.add_parser('report')
    p.add_argument('files', nargs='+')
    p.set_defaults(fn=cmd_report)
    a = ap.parse_args()
    a.fn(a)


if __name__ == '__main__':
    main()
