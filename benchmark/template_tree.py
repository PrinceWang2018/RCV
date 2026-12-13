"""Which predictions get another kinematic tree when the tree follows the template (engine 2.7.0)?

A multiloop is a ring of helices; the engine leaves one of its linkers out of the kinematic tree and closes it
afterwards. Up to 2.6.0 that was always the longest linker. From 2.7.0, with a template, the helices the template
places stay joined to each other and the multiloop is opened next to a helix without a template
(`rnafold3d.fold.FoldModel(known=)`, `PredictConfig.template_tree`). Where both rules open the same linkers the
tree is kept exactly, so only some predictions change. This script finds them among the leave-one-out queries of
`benchmark/template_selection.py`: for each query the real prediction is set up (secondary structures, template
search, hypotheses) and the trajectories are replaced by a comparison of the two trees.

    python benchmark/template_tree.py scan --workers 15           # -> benchmark/runs/template_tree/scan.jsonl, changed.txt
    python benchmark/template_tree.py scan --name long --min-len 251 --max-len 450 \
        --selection benchmark/runs/template_selection/long.json   # (a selection run with --min-len 251 --max-len 600)
    python benchmark/template_models.py run --label tree_off --queries @benchmark/runs/template_tree/changed.txt \
        --set template_tree=false
    python benchmark/template_models.py run --label tree_on --queries @benchmark/runs/template_tree/changed.txt
    python benchmark/template_models.py report --labels tree_off,tree_on --queries @benchmark/runs/template_tree/changed.txt
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
OUT = HERE / 'runs' / 'template_tree'
SELECTION = HERE / 'runs' / 'template_selection' / 'v074.json'
SEEN = {}


def _compare_trees(job):
    """In place of a trajectory: the linkers each rule leaves open for this hypothesis."""
    from rnafold3d.fold import FoldModel
    hyp, seq = job['hypothesis'], job['sequence']
    if hyp.get('torsions'):
        if hyp['id'] not in SEEN:
            kw = dict(explicit_loops=True, mod_pairs=hyp.get('mod_pairs') or (), z_pairs=hyp.get('z_pairs') or ())
            old = FoldModel(seq, hyp['pairs'], **kw)
            new = FoldModel(seq, hyp['pairs'], known=hyp['torsions'], **kw)
            open_old = sorted((L.a + 1, L.b + 1, L.n) for L in old.linkers if L.kind == 'closure')
            open_new = sorted((L.a + 1, L.b + 1, L.n) for L in new.linkers if L.kind == 'closure')
            known = {int(r) for r in hyp['torsions']}
            free = [b for b in new.bodies if b.kind == 'stem' and 2 * sum(r in known for r in b.residues) < len(b.residues)]
            SEEN[hyp['id']] = {'id': hyp['id'], 'source': hyp.get('source'), 'covered': len(known),
                               'changed': bool(new.tree_follows_template),
                               'opened_before': [x for x in open_old if x not in open_new],
                               'opened_now': [x for x in open_new if x not in open_old],
                               'stems_without_template': len(free), 'trajectories': 0}
        SEEN[hyp['id']]['trajectories'] += 1
    return {'trajectory': job['index'], 'ss_id': hyp['id'], 'seed': [job['seed'], job['index']], 'status': 'rejected',
            'reasons': ['skipped'], 'time_s': 0.0}


def _one(t):
    from rnafold3d.predict import predict, PredictConfig
    SEEN.clear()
    tmp = tempfile.mkdtemp(prefix='template_tree_')
    t0 = time.time()
    try:
        cfg = PredictConfig(n_models=5, trajectories=t['trajectories'], seed=42, workers=1, template_cutoff=t['release'],
                            template_exclude=(t['pdb'],))
        predict(t['sequence'], tmp, name=t['id'], config=cfg, log=None)
    except Exception as e:                                           # noqa: BLE001 - one query must not end the scan
        return {'id': t['id'], 'length': len(t['sequence']), 'error': f'{type(e).__name__}: {e}'}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return {'id': t['id'], 'length': len(t['sequence']), 'release': t['release'], 'title': t['title'][:70],
            'hypotheses': list(SEEN.values()), 'time_s': round(time.time() - t0, 1)}


def cmd_scan(a):
    import multiprocessing as mp
    from rnafold3d import predict as PRED
    from rnafold3d.templates import load_library
    lib = load_library()
    idx = {f"{m['pdb']}_{m['chain']}": k for k, m in enumerate(lib.meta)}
    casp = {t['pdb'].upper() for t in json.loads((HERE / 'casp16' / 'targets.json').read_text()) if t.get('pdb')}
    rows = [r for r in json.loads(Path(a.selection).read_text())['queries']
            if r['structure'] and a.min_len <= r['length'] <= a.max_len and r['query'].split('_')[0].upper() not in casp]
    ts = []
    for r in rows:
        m = lib.meta[idx[r['query']]]
        ts.append({'id': r['query'], 'pdb': m['pdb'], 'release': m['release'], 'sequence': lib.chain_seq(idx[r['query']]),
                   'title': m['title'], 'trajectories': a.trajectories})
    ts.sort(key=lambda t: -len(t['sequence']))
    print(f'{len(ts)} queries with a template ({a.min_len}-{a.max_len} nt)', flush=True)
    PRED._run_trajectory = _compare_trees          # inherited by the forked workers
    OUT.mkdir(parents=True, exist_ok=True)
    done = []
    tag = f'_{a.name}' if a.name else ''
    with open(OUT / f'scan{tag}.jsonl', 'w') as f, mp.get_context('fork').Pool(a.workers) as pool:
        for res in pool.imap_unordered(_one, ts):
            f.write(json.dumps(res) + '\n')
            f.flush()
            done.append(res)
    ok = [r for r in done if 'hypotheses' in r]
    changed = sorted((r for r in ok if any(h['changed'] for h in r['hypotheses'])), key=lambda r: r['length'])
    n_traj = sum(h['trajectories'] for r in ok for h in r['hypotheses'])
    n_changed = sum(h['trajectories'] for r in ok for h in r['hypotheses'] if h['changed'])
    (OUT / f'changed{tag}.txt').write_text('\n'.join(r['id'] for r in changed) + '\n')
    print(f"{len(ok)} queries, {len(done) - len(ok)} failed; another tree in {len(changed)} "
          f"(in the first template of {sum(r['hypotheses'][0]['changed'] for r in changed)}); "
          f"{n_changed} of {n_traj} template trajectories ({100 * n_changed / max(n_traj, 1):.1f}%)")
    for r in changed:
        print(f"  {r['id']:10s} {r['length']:4d} nt  " + '; '.join(
            f"{h['id']} {h['opened_before']} -> {h['opened_now']} x{h['trajectories']}" for h in r['hypotheses'] if h['changed']))
    print(f'wrote {OUT / f"scan{tag}.jsonl"}, {OUT / f"changed{tag}.txt"}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['scan'])
    ap.add_argument('--selection', default=str(SELECTION), help='a run of benchmark/template_selection.py (the queries)')
    ap.add_argument('--min-len', type=int, default=40)
    ap.add_argument('--max-len', type=int, default=250)
    ap.add_argument('--trajectories', type=int, default=16, help='as benchmark/template_models.py (decides the allocation)')
    ap.add_argument('--workers', type=int, default=15)
    ap.add_argument('--name', default='', help='suffix of the two output files')
    a = ap.parse_args()
    cmd_scan(a)


if __name__ == '__main__':
    main()
