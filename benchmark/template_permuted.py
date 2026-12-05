"""Development test of templates whose parts follow in another order in the query (engine 2.6.0,
`PredictConfig.template_rearranged`, `templates.rearranged_blocks`).

No set of experimental circular permutations with earlier templates is large enough to tune on, so the test is
made from library chains that have a same-molecule template released before them (the queries of
benchmark/template_selection.py whose best sequence hit has >= 90% identity and coverage): each chain is cut
inside the hairpin loop nearest to its middle, the two halves are swapped and the former ends are joined by a
linker of adenines long enough for their distance (3-6 nt). The reference is the chain's own experimental
C4' trace in the new order (no coordinates for the linker). Predictions are blind as in template_models.py
(templates released before the chain, its own PDB entry excluded); TM-score from US-align by residue index,
normalised by the reference.

What the test can show: that a rearranged template is found and that its two parts are placed against each
other as in the template. What it cannot show: how often real constructs are rearranged, and whether a
permutation changes the fold (here it does not, by construction). The blind check is CASP17 R2429, a permuted
group I intron (benchmark/casp17). PDB entries of the CASP16 and CASP17 targets are left out.

    python benchmark/template_permuted.py list
    python benchmark/template_permuted.py run --label on --workers 15
    python benchmark/template_permuted.py run --label off --workers 15 --set template_rearranged=false
    python benchmark/template_permuted.py report --labels off,on
"""
from __future__ import annotations

import argparse
import difflib
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
import template_models as TM          # noqa: E402

RUNS = HERE / 'runs' / 'template_permuted'


def permute(seq, xyz, pairs):
    """(new sequence, new C4' trace, cut position, linker length) or None when the chain cannot be permuted."""
    n = len(seq)
    ok = ~np.isnan(xyz[:, 0])
    if ok.sum() < 0.9 * n or not (ok[0] and ok[-1]):
        return None
    ends = float(np.linalg.norm(xyz[0] - xyz[-1]))
    if ends > 30.0:
        return None
    pairs = sorted((int(a), int(b)) for a, b in pairs)
    loops = [(i, j) for i, j in pairs if j - i - 1 >= 4 and not any(i < a and b < j for a, b in pairs)]
    if not loops:
        return None
    i, j = min(loops, key=lambda p: abs((p[0] + p[1]) / 2 - n / 2))
    cut = (i + j + 1) // 2                       # the new chain starts in the middle of that hairpin loop
    if min(cut, n - cut) < 25:
        return None
    link = int(min(6, max(3, math.ceil(ends / 5.5))))
    new_seq = seq[cut:] + 'A' * link + seq[:cut]
    new_xyz = np.vstack([xyz[cut:], np.full((link, 3), np.nan), xyz[:cut]])
    return new_seq, new_xyz, cut, link


def targets(a):
    from rnafold3d.templates import load_library
    lib = load_library()
    idx = {f"{m['pdb']}_{m['chain']}": k for k, m in enumerate(lib.meta)}
    casp = set()
    for name in ('casp16', 'casp17'):
        f = HERE / name / 'targets.json'
        if f.exists():
            casp |= {(t.get('pdb') or '').upper() for t in json.loads(f.read_text())}
    out = []
    for r in json.loads(Path(a.selection).read_text())['queries']:
        hits = r.get('sequence') or []
        if not hits or hits[0]['identity'] < 0.9 or hits[0]['coverage'] < 0.9:
            continue
        if not (a.min_len <= r['length'] <= a.max_len) or r['query'].split('_')[0].upper() in casp:
            continue
        k = idx.get(r['query'])
        if k is None:
            continue
        seq = lib.chain_seq(k)
        if set(seq) - set('ACGU'):
            continue
        if any(difflib.SequenceMatcher(None, seq, t['original'], autojunk=False).ratio() > 0.7 for t in out):
            continue                              # one chain per family (tRNA, 5S rRNA, ... appear many times)
        if sum(len(t['original']) // 10 == len(seq) // 10 for t in out) >= a.per_bin:
            continue                              # tRNAs of different species still differ by > 30%: cap each length
        p = permute(seq, lib.chain_xyz(k), lib.chain_pairs(k))
        if p is None:
            continue
        m = lib.meta[k]
        out.append({'id': r['query'], 'index': k, 'pdb': m['pdb'], 'release': m['release'], 'original': seq,
                    'sequence': p[0], 'xyz': p[1], 'cut': p[2], 'linker': p[3], 'title': m['title']})
    step = max(1, len(out) // a.n)
    return lib, out[::step][:a.n]


def cmd_list(a):
    _lib, ts = targets(a)
    for t in ts:
        print(f"{t['id']:10s} {len(t['original']):4d} nt, cut after {t['cut']}, linker {t['linker']} nt, before "
              f"{t['release']}  {t['title'][:70]}")
    print(len(ts), 'targets')


def cmd_run(a):
    from rnafold3d.predict import predict, PredictConfig
    _lib, ts = targets(a)
    print(f'{len(ts)} targets', flush=True)
    for t in ts:
        out = RUNS / a.label / t['id']
        if (out / 'metadata' / 'manifest.json').exists():
            continue
        if out.exists():
            shutil.rmtree(out)
        cfg = PredictConfig(n_models=5, trajectories=a.trajectories, seed=a.seed, workers=a.workers,
                            template_cutoff=t['release'], template_exclude=(t['pdb'],), **TM._extra(a))
        print(f"== {t['id']} ({len(t['sequence'])} nt, before {t['release']})", flush=True)
        try:
            man = predict(t['sequence'], out, name=t['id'], config=cfg, log=None)
        except Exception as exc:                  # a failed chain is reported, the others still run
            print(f'    failed: {type(exc).__name__}: {exc}', flush=True)
            continue
        print('   ', man['statistics'], [(h['label'], h['coverage'], h.get('rearranged', 0))
                                         for h in man['input']['templates'].get('hits', [])], flush=True)


def evaluate(label, ts):
    rows = {}
    tmp = RUNS / label / '_traces'
    tmp.mkdir(parents=True, exist_ok=True)
    for t in ts:
        run = RUNS / label / t['id']
        mp = run / 'metadata' / 'manifest.json'
        if not mp.exists():
            continue
        man = json.loads(mp.read_text())
        n = len(t['sequence'])
        TM.write_trace(tmp / 'ref.pdb', t['sequence'], t['xyz'])
        models = []
        for c in man['conformers']:
            TM.write_trace(tmp / 'model.pdb', t['sequence'], TM.model_c4(run / c['files']['pdb'], n))
            models.append({'tm': TM.tm(tmp / 'model.pdb', tmp / 'ref.pdb'), 'template': c.get('template')})
        hits = man['input'].get('templates', {}).get('hits', [])
        rows[t['id']] = {'length': n, 'models': models, 'time': man['statistics']['wall_time_s'],
                         'valid': man['statistics']['valid'],
                         'templates': [[h['label'], h['coverage'], h.get('rearranged', 0)] for h in hits]}
    shutil.rmtree(tmp, ignore_errors=True)
    return rows


def cmd_report(a):
    _lib, ts = targets(a)
    labels = a.labels.split(',')
    res = {lab: evaluate(lab, ts) for lab in labels}
    common = [t['id'] for t in ts if all(res[lab].get(t['id'], {}).get('models') for lab in labels)]
    print(f'{len(common)} of {len(ts)} targets with models in every run ({", ".join(labels)})')
    top = {lab: np.array([res[lab][q]['models'][0]['tm'] for q in common]) for lab in labels}
    best = {lab: np.array([max(m['tm'] for m in res[lab][q]['models']) for q in common]) for lab in labels}
    print(f"{'target':10s} {'nt':>4s}  " + '  '.join(f'{lab + " m1":>10s} {lab + " best":>10s} {"coverage":>8s}' for lab in labels))
    for k, q in enumerate(common):
        cells = []
        for lab in labels:
            cov = res[lab][q]['templates'][0][1] if res[lab][q]['templates'] else 0.0
            cells.append(f'{top[lab][k]:10.3f} {best[lab][k]:10.3f} {cov:8.2f}')
        print(f"{q:10s} {res[labels[0]][q]['length']:4d}  " + '  '.join(cells))
    for lab in labels:
        print(f"{lab:8s} model 1 {top[lab].mean():.3f}  best of 5 {best[lab].mean():.3f}  "
              f"time {sum(res[lab][q]['time'] for q in common):.0f} s")
    if len(labels) == 2 and len(common) > 1:
        rng = np.random.default_rng(1)
        for name, v in (('model 1', top), ('best of 5', best)):
            d = v[labels[1]] - v[labels[0]]
            boot = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(20000)])
            print(f'{name}: {labels[1]} - {labels[0]} = {d.mean():+.4f} (95% interval {np.percentile(boot, 2.5):+.4f} to '
                  f'{np.percentile(boot, 97.5):+.4f}); better by > 0.02 in {int((d > 0.02).sum())}, worse in {int((d < -0.02).sum())}')
    (RUNS / 'report.json').write_text(json.dumps({lab: res[lab] for lab in labels}, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['list', 'run', 'report'])
    ap.add_argument('--label', default='on')
    ap.add_argument('--labels', default='off,on')
    ap.add_argument('--selection', default=str(TM.SELECTION))
    ap.add_argument('-n', type=int, default=12, help='number of targets (evenly spaced over the eligible chains)')
    ap.add_argument('--min-len', type=int, default=60)
    ap.add_argument('--max-len', type=int, default=200)
    ap.add_argument('--per-bin', type=int, default=2, help='chains per 10-nt length bin')
    ap.add_argument('--trajectories', type=int, default=16)
    ap.add_argument('--workers', type=int, default=15)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--set', default='', help='PredictConfig fields, key=value,...')
    a = ap.parse_args()
    {'list': cmd_list, 'run': cmd_run, 'report': cmd_report}[a.command](a)


if __name__ == '__main__':
    main()
