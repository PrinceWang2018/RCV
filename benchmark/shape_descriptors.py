"""Shape descriptors of RNA 3D structures: where the engine's models differ from experimental structures.

The selection rules of the CASP17 winner (Nucleo, agentic playbook) name a few physical properties that tell an
admissible model from an inadmissible one before any score is looked at. This script measures them on
experimental structures, on the engine's models and on models of other methods, so that a difference can be
turned into a term of the engine's score or a filter, and tested:

  rg_ratio      radius of gyration of the C4' atoms / (5.5 N^(1/3) A). Playbook GATE-05: 0.82 to 1.01 for folded
                RNA (a flag, not a gate: two of its reference structures are outside).
  dangling      fraction of the unpaired nucleotides outside hairpin loops and chain ends whose base touches no
                base other than its two chain neighbours (playbook SCO-03: "every unpaired nucleotide outside a
                terminal loop is engaged: a tertiary pair or a stack on a non-neighbour")
  unstacked     fraction of all nucleotides whose base touches no other base at all
  stacked_next  fraction of consecutive nucleotides whose bases are stacked (ring centroids within 5 A, planes
                within 35 degrees)
  coaxial       fraction of the helix ends that are stacked on the end of another helix (playbook GATE-11:
                "folded RNA usually stacks its stems coaxially")
  contacts      mean number of nucleotides within 12 A (C4') of a nucleotide, chain neighbours +-3 left out

  python benchmark/shape_descriptors.py files MODEL.pdb [MODEL.pdb ...]
  python benchmark/shape_descriptors.py dev --label all075        # dev chains: experiment, candidates, correlation
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))

RING = {'A': ('N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4'), 'G': ('N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4'),
        'C': ('N1', 'C2', 'N3', 'C4', 'C5', 'C6'), 'U': ('N1', 'C2', 'N3', 'C4', 'C5', 'C6')}
NAMES = ('rg_ratio', 'dangling', 'unstacked', 'stacked_next', 'coaxial', 'contacts')


def read_chain(path):
    """Residues (objects with .index, .base, .atoms) of the first RNA chain of a PDB or mmCIF file."""
    from rnafold3d.structure_io import read_structure
    chains, _meta = read_structure(path)
    ch = next(iter(chains.values()))
    return [r for r in ch.residues if r.base in 'ACGU' and "C4'" in r.atoms]


def _plane(x):
    c = x.mean(axis=0)
    _u, _s, vt = np.linalg.svd(x - c)
    return c, vt[2]


def descriptors(res):
    """Dictionary of the descriptors of the module text for a list of residues."""
    from rnafold3d.annotate import canonical_pairs, nested_subset
    from rnafold3d.fold import stems_from_pairs
    n = len(res)
    idx = {r.index: k for k, r in enumerate(res)}
    c4 = np.array([r.atoms["C4'"] for r in res], float)
    rg = float(np.sqrt(np.mean(np.sum((c4 - c4.mean(axis=0)) ** 2, axis=1))))
    out = {'n': n, 'rg': round(rg, 2), 'rg_ratio': round(rg / (5.5 * n ** (1.0 / 3.0)), 3)}
    pairs = [(idx[i], idx[j]) for i, j, _t in canonical_pairs(res)]
    nested, _crossing = nested_subset(pairs)
    paired = {x for p in pairs for x in p}
    # bases: ring atoms, centroid and plane normal
    ring, owner, cen, nrm, has = [], [], np.zeros((n, 3)), np.zeros((n, 3)), np.zeros(n, bool)
    for k, r in enumerate(res):
        x = np.array([r.atoms[a] for a in RING[r.base] if a in r.atoms], float)
        if len(x) >= 5:
            has[k] = True
            cen[k], nrm[k] = _plane(x)
            ring.append(x)
            owner += [k] * len(x)
    touch = [set() for _ in range(n)]
    if ring:
        X = np.vstack(ring)
        owner = np.array(owner)
        for a, b in cKDTree(X).query_pairs(4.0, output_type='ndarray'):
            i, j = owner[a], owner[b]
            if i != j:
                touch[i].add(j)
                touch[j].add(i)
    # unpaired nucleotides outside hairpin loops and the chain ends
    partner = dict(nested)
    hairpin = set()
    for i, j in nested:
        if not any(i < a < j for a in partner):          # no pair inside: a hairpin loop
            hairpin.update(range(i + 1, j))
    first = min(paired) if paired else 0
    last = max(paired) if paired else n - 1
    inner = [k for k in range(n) if has[k] and k not in paired and k not in hairpin and first < k < last]
    if inner:
        gone = sum(1 for k in inner if not any(abs(res[j].index - res[k].index) > 1 for j in touch[k]))
        out['dangling'] = round(gone / len(inner), 3)
        out['n_inner_unpaired'] = len(inner)
    out['unstacked'] = round(float(np.mean([not touch[k] for k in range(n) if has[k]])), 3) if has.any() else None
    st = []
    for k in range(n - 1):
        if has[k] and has[k + 1] and res[k + 1].index == res[k].index + 1:
            d = float(np.linalg.norm(cen[k] - cen[k + 1]))
            ang = np.degrees(np.arccos(min(1.0, abs(float(nrm[k] @ nrm[k + 1])))))
            st.append(d < 5.0 and ang < 35.0)
    out['stacked_next'] = round(float(np.mean(st)), 3) if st else None
    # helix ends stacked on the end of another helix
    stems = [s for s in stems_from_pairs(sorted(nested)) if len(s) >= 2]
    ends = []
    for h, s in enumerate(stems):
        for (i, j), (i2, j2) in ((s[0], s[1]), (s[-1], s[-2])):
            if has[i] and has[j] and has[i2] and has[j2]:
                c = 0.5 * (cen[i] + cen[j])
                v = c - 0.5 * (cen[i2] + cen[j2])
                ends.append((h, c, v / (np.linalg.norm(v) + 1e-9)))
    out['n_helices'] = len(stems)
    if len(stems) >= 2 and ends:
        ok = 0
        for a, (ha, ca, va) in enumerate(ends):
            for b, (hb, cb, vb) in enumerate(ends):
                if ha == hb:
                    continue
                d = cb - ca
                dist = float(np.linalg.norm(d))
                if dist < 7.5 and float(d @ va) / dist > 0.5 and float(-d @ vb) / dist > 0.5:
                    ok += 1
                    break
        out['coaxial'] = round(ok / len(ends), 3)
    tree = cKDTree(c4)
    near = tree.query_ball_point(c4, 12.0)
    out['contacts'] = round(float(np.mean([sum(1 for j in nb if abs(j - k) > 3) for k, nb in enumerate(near)])), 2)
    out['paired'] = round(len(paired) / n, 3)
    return out


def tm(model, ref):
    exe = shutil.which('USalign') or str(Path(sys.executable).parent / 'USalign')
    p = subprocess.run([exe, str(model), str(ref), '-mol', 'RNA', '-TMscore', '1', '-outfmt', '2'],
                       capture_output=True, text=True, check=True)
    row = [l for l in p.stdout.splitlines() if l and not l.startswith('#')][-1].split('\t')
    return float(row[3])


def spearman(x, y):
    from scipy.stats import spearmanr
    if len(x) < 5 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    return float(spearmanr(x, y).correlation)


def cmd_files(a):
    rows = []
    for f in a.paths:
        try:
            d = descriptors(read_chain(f))
        except Exception as e:
            print(f, 'failed:', type(e).__name__, e)
            continue
        rows.append((f, d))
        print(Path(f).name[:40].ljust(40), ' '.join(f"{k}={d.get(k)}" for k in ('n',) + NAMES))
    return rows


def cmd_dev(a):
    """Dev chains: descriptors of the experiment and of every candidate of a run, their correlation with the
    TM-score inside a chain, and what a filter on a descriptor does to the first choice."""
    runs = HERE / 'runs' / 'dev_templates' / a.label
    samples = HERE / 'data' / 'samples'
    table = []
    for d in sorted(runs.iterdir()):
        ref = samples / d.name / 'reference.pdb'
        cdir = d / 'candidates'
        if not ref.exists() or not cdir.exists():
            continue
        scores = {int(r['trajectory']): r for r in csv.DictReader((d / 'metadata' / 'scores.csv').open())}
        native = descriptors(read_chain(ref))
        cands = []
        for p in sorted(cdir.glob('traj_*.pdb')):
            k = int(p.stem.split('_')[1])
            if k not in scores or not scores[k].get('total_score'):
                continue
            try:
                dd = descriptors(read_chain(p))
            except Exception:
                continue
            dd.update({'traj': k, 'tm': tm(p, ref), 'score': float(scores[k]['total_score']),
                       'chosen': scores[k].get('selected_as') or ''})
            cands.append(dd)
        if cands:
            man = json.loads((d / 'metadata' / 'manifest.json').read_text())
            table.append({'id': d.name, 'native': native, 'candidates': cands,
                          'template': bool((man['input'].get('templates') or {}).get('hits'))})
            print(d.name, native['n'], 'nt,', len(cands), 'candidates', flush=True)
    out = HERE / 'runs' / f'shape_descriptors_{a.label}.json'
    out.write_text(json.dumps(table))
    summarise(table)


def summarise(table):
    for title, part in (('chains without a template', [t for t in table if not t.get('template')]),
                        ('chains with a template', [t for t in table if t.get('template')])):
        part = [t for t in part if len(t['candidates']) >= 2]
        if not part:
            continue
        print(f"\n== {title} ({len(part)}) ==")
        print(f"{'descriptor':14s} {'experiment':>18s} {'candidates':>18s} {'model 1':>9s} {'mean Spearman with TM':>24s} {'chains +/-':>12s}")
        for name in NAMES:
            nat = [t['native'][name] for t in part if t['native'].get(name) is not None]
            cand = [c[name] for t in part for c in t['candidates'] if c.get(name) is not None]
            first = [c[name] for t in part for c in t['candidates'] if c['chosen'] == 'conf_001' and c.get(name) is not None]
            rho = [r for r in (spearman([c[name] for c in t['candidates'] if c.get(name) is not None],
                                        [c['tm'] for c in t['candidates'] if c.get(name) is not None]) for t in part)
                   if r is not None and not np.isnan(r)]
            print(f"{name:14s} {np.mean(nat):8.3f} ± {np.std(nat):5.3f}   {np.mean(cand):8.3f} ± {np.std(cand):5.3f}  "
                  f"{np.mean(first):8.3f}  {(np.mean(rho) if rho else float('nan')):12.3f} (n={len(rho):2d})   "
                  f"{sum(r > 0.2 for r in rho):3d} / {sum(r < -0.2 for r in rho):3d}")
        if 'without' not in title:
            continue
        # first choice: the engine's, and the lowest score among the candidates inside the experimental range
        base = [next((c['tm'] for c in t['candidates'] if c['chosen'] == 'conf_001'),
                     min(t['candidates'], key=lambda c: c['score'])['tm']) for t in part]
        best = [max(c['tm'] for c in t['candidates']) for t in part]
        rand = [float(np.mean([c['tm'] for c in t['candidates']])) for t in part]
        print(f"\nmodel 1 of the engine: {np.mean(base):.4f}; a random candidate: {np.mean(rand):.4f}; "
              f"the best candidate: {np.mean(best):.4f}")
        for name in NAMES:
            nat = np.array([t['native'][name] for t in table if t['native'].get(name) is not None])
            lo, hi = np.percentile(nat, [10, 90])
            picked = []
            for t in part:
                ok = [c for c in t['candidates'] if c.get(name) is not None and lo <= c[name] <= hi]
                picked.append(min(ok or t['candidates'], key=lambda c: c['score'])['tm'])
            d = np.array(picked) - np.array(base)
            print(f"  lowest score among candidates with {name} in the experimental range {lo:.2f}-{hi:.2f}: "
                  f"{np.mean(picked):.4f} ({np.mean(d):+.4f}; {int((d > 0.005).sum())} better, {int((d < -0.005).sum())} worse)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['files', 'dev', 'summary'])
    ap.add_argument('paths', nargs='*')
    ap.add_argument('--label', default='all075')
    a = ap.parse_args()
    if a.command == 'files':
        cmd_files(a)
    elif a.command == 'dev':
        cmd_dev(a)
    else:
        summarise(json.loads((HERE / 'runs' / f'shape_descriptors_{a.label}.json').read_text()))


if __name__ == '__main__':
    main()
