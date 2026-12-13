"""Geometry of the models: the all-atom checks of RCV (rnafold3d.checks, `rnafold3d validate`) on Nucleo's models
and on RCV's own.

A model passes when every nucleotide has its heavy atoms, every bond length and bond angle is within the calibrated
range, the chain has no break (O3'-P 1.50-1.72 A), the ribose has the D chirality and no two non-bonded heavy
atoms are closer than 2.2 A. RCV writes only models that pass; a deep-learning model is not built under such
rules. The Nucleo documentation says so itself ("Raw Nucleo structures carry clashes and strained covalent
geometry", docs/postprocessing.md) and makes an OpenMM energy minimisation part of the prediction, so both are
counted here: the models as the network writes them, and after Nucleo's own standard minimisation (recipe openmm,
model family v1, 100 iterations).

    python benchmark/nucleo_eval/validity.py --raw ~/.rcv/benchmarks/nucleo/runs/eval_postcasp \
        --relaxed ~/.rcv/benchmarks/nucleo/runs/relaxed [--rcv NAME=RUN_FOLDER ...]

--raw: folders <target>/*/fleet_top_5_by_plddt/rank_0N_pdb.pdb; --relaxed: <target>/rank_0N.refined.cif;
--rcv: RCV runs of compare.py (their first five models). Only the RNA chain of the target is checked. The
minimisation removes the 5' phosphate of the chain (the force field has no template for it); a missing 5'
phosphate is not an error in these checks.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
TARGETS = json.loads((HERE / 'targets.json').read_text())['targets']


def check(path, seq):
    """{'passed', 'issue_counts'} of the chain of a file that is the target (its sequence), or None."""
    from rnafold3d.structure_io import read_structure
    from rnafold3d.checks import validate_model
    from rnafold3d.build import atom_order
    chains, _ = read_structure(path)
    best = None
    for ch in chains.values():
        if ch.sequence == seq or (best is None and len(ch.sequence) == len(seq)):
            best = ch
            if ch.sequence == seq:
                break
    if best is None:
        return None
    rm = best.residue_map()
    res = [{k: v for k, v in (rm[i + 1].atoms.items() if i + 1 in rm else []) if k in atom_order(seq[i])}
           for i in range(len(seq))]
    rep = validate_model(seq, res)
    return {'passed': bool(rep['passed']), 'issue_counts': dict(rep['issue_counts'])}


def files_of(kind, folder, t):
    folder = Path(folder).expanduser()
    if kind == 'raw':
        return sorted(folder.glob(f"{t['id']}/*/fleet_top_5_by_plddt/rank_0[1-5]_pdb.pdb"))
    if kind == 'relaxed':
        return sorted((folder / t['id']).glob('rank_0[1-5].refined.cif'))
    man = folder / t['id'] / 'metadata' / 'manifest.json'
    if not man.exists():
        return []
    return [folder / t['id'] / c['files']['pdb'] for c in json.loads(man.read_text())['conformers'][:5]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--raw', default='', help="Nucleo models as written")
    ap.add_argument('--relaxed', default='', help="Nucleo models after its own minimisation")
    ap.add_argument('--rcv', action='append', default=[], help='NAME=RUN_FOLDER of an RCV run; may be repeated')
    ap.add_argument('--out', default=str(HERE / 'results' / 'validity.json'))
    a = ap.parse_args()
    sources = []
    if a.raw:
        sources.append(('Nucleo, as written', 'raw', a.raw))
    if a.relaxed:
        sources.append(('Nucleo, after its minimisation', 'relaxed', a.relaxed))
    for item in a.rcv:
        name, folder = item.split('=', 1)
        sources.append((name, 'rcv', folder))
    per = {}
    for name, kind, folder in sources:
        for t in TARGETS:
            recs = [check(f, t['sequence']) for f in files_of(kind, folder, t)]
            recs = [r for r in recs if r is not None]
            if recs:
                per.setdefault(name, {})[t['id']] = recs
    common = sorted(set.intersection(*[set(v) for v in per.values()])) if per else []
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({'targets_in_every_source': common, 'per_target': per}, indent=1))
    print(f'{len(common)} targets that every source has models for: {", ".join(common)}')
    print(f"{'source':34s} {'models':>6s} {'pass':>5s} {'first model passes':>19s}   issues in all models (models with the issue)")
    for name, _kind, _folder in sources:
        if name not in per:
            continue
        recs = [r for t in common for r in per[name][t]]
        first = [per[name][t][0] for t in common]
        issues, models = collections.Counter(), collections.Counter()
        for r in recs:
            issues.update(r['issue_counts'])
            models.update(r['issue_counts'].keys())
        detail = ', '.join(f'{k} {issues[k]} ({models[k]})' for k in sorted(issues, key=lambda k: -issues[k])) or 'none'
        print(f"{name:34s} {len(recs):6d} {sum(r['passed'] for r in recs):5d} {sum(r['passed'] for r in first):12d} of {len(first):<3d}   {detail}")


if __name__ == '__main__':
    main()
