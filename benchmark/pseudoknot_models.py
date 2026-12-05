"""Development test of the pseudoknot hypothesis in 3D (`PredictConfig.pseudoknots`): off, 'auto' (the crossing
helix as base-pair restraints, engine 2.3.0) and 'contacts' (its pairs only have to be near each other, 2.6.0).

Queries are library chains for which the 2D search proposes a crossing helix (pseudoknots.hypothesis), whether or
not the experimental structure has it: that is the situation of a real prediction. One chain per family
(sequences more than 70% alike are skipped), at most two per 10-nt length bin, PDB entries of the CASP16 and CASP17
targets left out. Predictions are without templates (the question is what the physics model does with the
hypothesis); junction and loop fragments come from structures released before the chain, its own entry excluded.
TM-score from US-align by residue index against the chain's experimental C4' trace, as in template_models.py.

    python benchmark/pseudoknot_models.py list
    python benchmark/pseudoknot_models.py run --label off --workers 15
    python benchmark/pseudoknot_models.py run --label contacts --workers 15 --set pseudoknots=contacts
    python benchmark/pseudoknot_models.py run --label auto --workers 15 --set pseudoknots=auto
    python benchmark/pseudoknot_models.py report --labels off,contacts,auto
"""
from __future__ import annotations

import argparse
import difflib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE))
import template_models as TM          # noqa: E402

RUNS = HERE / 'runs' / 'pseudoknot_models'


def targets(a):
    from rnafold3d.templates import load_library
    from rnafold3d import pseudoknots as PK
    from rnafold3d.annotate import nested_subset
    cache = RUNS / f'targets_{a.since}_{a.min_len}_{a.max_len}_{a.n}.json'
    lib = load_library()
    if cache.exists():
        return lib, json.loads(cache.read_text())
    casp = set()
    for name in ('casp16', 'casp17'):
        f = HERE / name / 'targets.json'
        if f.exists():
            casp |= {(t.get('pdb') or '').upper() for t in json.loads(f.read_text())}
    out = []
    for k, m in enumerate(lib.meta):
        if (m['release'] or '') < a.since or not (a.min_len <= m['length'] <= a.max_len) or m['pdb'].upper() in casp:
            continue
        seq = lib.chain_seq(k)
        if set(seq) - set('ACGU') or np.isnan(lib.chain_xyz(k)[:, 0]).mean() > 0.05:
            continue
        if any(difflib.SequenceMatcher(None, seq, t['sequence'], autojunk=False).ratio() > 0.7 for t in out):
            continue
        if sum(len(t['sequence']) // 10 == len(seq) // 10 for t in out) >= 2:
            continue
        h = PK.hypothesis(seq, 37.0)
        if h is None:
            continue
        true_pairs = {(min(int(x), int(y)), max(int(x), int(y))) for x, y in lib.chain_pairs(k)}
        _nested, crossing = nested_subset(sorted(true_pairs))
        proposed = [(i - 1, j - 1) for i, j in h['pseudoknot_pairs']]
        out.append({'id': f"{m['pdb']}_{m['chain']}", 'index': k, 'pdb': m['pdb'], 'release': m['release'],
                    'sequence': seq, 'title': m['title'], 'proposed': proposed,
                    'proposed_in_experiment': sum(p in true_pairs for p in proposed),
                    'experiment_crossing_pairs': len(crossing)})
    out = out[::max(1, len(out) // a.n)][:a.n]
    RUNS.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out, indent=1))
    return lib, out


def cmd_list(a):
    _lib, ts = targets(a)
    for t in ts:
        print(f"{t['id']:10s} {len(t['sequence']):4d} nt  proposed helix {len(t['proposed'])} pairs, "
              f"{t['proposed_in_experiment']} of them in the experiment (which has {t['experiment_crossing_pairs']} "
              f"crossing pairs)  {t['title'][:60]}")
    right = sum(t['proposed_in_experiment'] >= 0.5 * len(t['proposed']) for t in ts)
    print(f'{len(ts)} chains; the proposed helix is in the experiment for {right}')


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
        cfg = PredictConfig(n_models=5, trajectories=a.trajectories, seed=a.seed, workers=a.workers, templates='off',
                            template_cutoff=t['release'], template_exclude=(t['pdb'],), **TM._extra(a))
        print(f"== {t['id']} ({len(t['sequence'])} nt, before {t['release']})", flush=True)
        try:
            man = predict(t['sequence'], out, name=t['id'], config=cfg, log=None)
        except Exception as exc:
            print(f'    failed: {type(exc).__name__}: {exc}', flush=True)
            continue
        print('   ', man['statistics'], [c['secondary_structure_id'] for c in man['conformers']], flush=True)


def evaluate(label, ts, lib):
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
        TM.write_trace(tmp / 'ref.pdb', t['sequence'], lib.chain_xyz(t['index']))
        src = {h['id']: h['source'] for h in man['input']['secondary_structures']}
        models = []
        for c in man['conformers']:
            TM.write_trace(tmp / 'model.pdb', t['sequence'], TM.model_c4(run / c['files']['pdb'], n))
            models.append({'tm': TM.tm(tmp / 'model.pdb', tmp / 'ref.pdb'),
                           'pseudoknot': src.get(c['secondary_structure_id'], '').startswith('vienna_pseudoknot')})
        rows[t['id']] = {'length': n, 'models': models, 'time': man['statistics']['wall_time_s'],
                         'valid': man['statistics']['valid']}
    shutil.rmtree(tmp, ignore_errors=True)
    return rows


def cmd_report(a):
    lib, ts = targets(a)
    labels = a.labels.split(',')
    res = {lab: evaluate(lab, ts, lib) for lab in labels}
    common = [t for t in ts if all(res[lab].get(t['id'], {}).get('models') for lab in labels)]
    print(f'{len(common)} of {len(ts)} targets with models in every run ({", ".join(labels)})')
    top = {lab: np.array([res[lab][t['id']]['models'][0]['tm'] for t in common]) for lab in labels}
    best = {lab: np.array([max(m['tm'] for m in res[lab][t['id']]['models']) for t in common]) for lab in labels}
    print(f"{'target':10s} {'nt':>4s} {'helix right':>11s}  " + '  '.join(f'{lab + " m1":>12s} {lab + " best":>12s}' for lab in labels))
    for k, t in enumerate(common):
        ok = f"{t['proposed_in_experiment']}/{len(t['proposed'])}"
        print(f"{t['id']:10s} {len(t['sequence']):4d} {ok:>11s}  " + '  '.join(
            f"{top[lab][k]:11.3f}{'*' if res[lab][t['id']]['models'][0]['pseudoknot'] else ' '} {best[lab][k]:12.3f}" for lab in labels))
    print('(* = model 1 comes from the pseudoknot hypothesis)')
    right = np.array([t['proposed_in_experiment'] >= 0.5 * len(t['proposed']) for t in common])
    for lab in labels:
        line = f"{lab:9s} model 1 {top[lab].mean():.3f}  best of 5 {best[lab].mean():.3f}"
        if right.any() and (~right).any():
            line += (f"  | helix in the experiment ({int(right.sum())}): {top[lab][right].mean():.3f} / {best[lab][right].mean():.3f}"
                     f"  | not ({int((~right).sum())}): {top[lab][~right].mean():.3f} / {best[lab][~right].mean():.3f}")
        print(line + f"  time {sum(res[lab][t['id']]['time'] for t in common):.0f} s")
    rng = np.random.default_rng(1)
    for lab in labels[1:]:
        for name, v in (('model 1', top), ('best of 5', best)):
            d = v[lab] - v[labels[0]]
            boot = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(20000)])
            print(f'{name}: {lab} - {labels[0]} = {d.mean():+.4f} (95% interval {np.percentile(boot, 2.5):+.4f} to '
                  f'{np.percentile(boot, 97.5):+.4f}); better by > 0.02 in {int((d > 0.02).sum())}, worse in {int((d < -0.02).sum())}')
    (RUNS / 'report.json').write_text(json.dumps({lab: res[lab] for lab in labels}, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['list', 'run', 'report'])
    ap.add_argument('--label', default='off')
    ap.add_argument('--labels', default='off,contacts,auto')
    ap.add_argument('-n', type=int, default=16, help='number of chains (evenly spaced over the eligible ones)')
    ap.add_argument('--since', default='2015-01-01')
    ap.add_argument('--min-len', type=int, default=40)
    ap.add_argument('--max-len', type=int, default=130)
    ap.add_argument('--trajectories', type=int, default=12)
    ap.add_argument('--workers', type=int, default=15)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--set', default='', help='PredictConfig fields, key=value,...')
    a = ap.parse_args()
    {'list': cmd_list, 'run': cmd_run, 'report': cmd_report}[a.command](a)


if __name__ == '__main__':
    main()
