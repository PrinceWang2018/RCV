"""What the pair representation of Nucleo knows before any structure is built, measured against the experiment.

Nucleo (and AlphaFold 3) predict, from the trunk alone, a distribution of the distance between every two
nucleotides (the distogram head). `tools/nucleo_trunk.py` (kept with the Nucleo checkout, see docs/NUCLEO.md)
writes these maps without running the structure generation. This script compares them with the experimental
structures of the Nucleo evaluation targets, for the model run on the sequence alone and with its alignment:

  pairs      canonical base pairs of the experiment: how many the map has (probability of a distance below 8 A
             above 0.5), and the F1 of the pairs read from the map (mutual best partners that can pair), next to
             the minimum-free-energy structure of ViennaRNA, which is where the RCV engine starts
  crossing   the pairs of the experiment that cross the nested structure (pseudoknots): how many the map has
  tertiary   contacts of the experiment that are neither a base pair nor next to one in a helix, at least six
             nucleotides apart: how many of the K most probable such contacts of the map are real (K = their
             number in the experiment), and how many of the real ones the map gives a probability above 0.5

Distances are between the atoms the model uses for a nucleotide (C4 of purines, C2 of pyrimidines).

The tertiary contacts are also sorted by how far apart the two nucleotides are in the secondary structure of the
experiment (steps along the backbone or across a base pair):

  next to a helix      at most 3 steps (across a groove, at a helix end)
  inside one loop      both unpaired in the same loop or junction
  around one junction  4 to 6 steps
  long range           more than 6 steps: helix packing, loop-loop and loop-helix contacts

and counted for each source: the two kinds of map (found: probability above 0.5) and, when given, the first 3D
model of RCV and of Nucleo (found: closer than 8 A in the model).

    python benchmark/nucleo_eval/distance_maps.py --maps ~/.rcv/benchmarks/nucleo/runs/trunk \
        [--rcv-runs benchmark/nucleo_eval/runs_v078] [--nucleo-models ~/.rcv/benchmarks/nucleo/runs/eval_postcasp] \
        [--nucleo-single-models ~/.rcv/benchmarks/nucleo/runs/eval_single]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
CANON = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}


def reference(path, seq):
    """(rep-atom coordinates [n, 3] with NaN where unobserved, canonical pairs, crossing pairs) of a reference in
    target numbering."""
    from rnafold3d.annotate import canonical_pairs, nested_subset
    res = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('ATOM'):
            res.setdefault(int(line[22:26]) - 1, {})[line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    n = len(seq)
    X = np.full((n, 3), np.nan)
    for k, atoms in res.items():
        a = atoms.get('C4' if seq[k] in 'AG' else 'C2')
        if a is not None:
            X[k] = a
    objs = [SimpleNamespace(index=k, base=seq[k], atoms=a) for k, a in sorted(res.items())]
    pairs = [(i, j) for i, j, _t in canonical_pairs(objs)]
    nested, crossing = nested_subset(pairs)
    return X, sorted(pairs), sorted(crossing)


def pairs_from_map(p8, seq, min_p=0.5):
    """Mutual best partners with a contact probability above min_p whose letters can pair."""
    n = len(seq)
    P = p8.copy()
    for i in range(n):
        for j in range(n):
            if abs(i - j) < 4 or seq[i] + seq[j] not in CANON:
                P[i, j] = 0.0
    out = []
    best = P.argmax(axis=1)
    for i in range(n):
        j = int(best[i])
        if i < j and P[i, j] > min_p and int(best[j]) == i:
            out.append((i, j))
    return out


def f1(got, truth):
    got, truth = set(got), set(truth)
    tp = len(got & truth)
    return 2 * tp / (len(got) + len(truth)) if got or truth else None


def mfe_pairs(seq):
    import RNA
    from rnafold3d.annotate import dotbracket_to_pairs
    s, _e = RNA.fold(seq)
    return [(i - 1, j - 1) for i, j in dotbracket_to_pairs(s)]


CLASSES = ('next to a helix', 'inside one loop', 'around one junction', 'long range')


def graph_distance(n, pairs):
    """Steps between any two nucleotides along the backbone or across a base pair."""
    import collections
    adj = [[] for _ in range(n)]
    for i in range(n - 1):
        adj[i].append(i + 1)
        adj[i + 1].append(i)
    for i, j in pairs:
        adj[i].append(j)
        adj[j].append(i)
    G = np.full((n, n), 10 ** 6, int)
    for s in range(n):
        G[s, s] = 0
        q = collections.deque([s])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if G[s, v] > G[s, u] + 1:
                    G[s, v] = G[s, u] + 1
                    q.append(v)
    return G


def tertiary_contacts(seq, X, pairs, crossing):
    """(i, j, class) of the experiment's tertiary contacts (module text), i < j."""
    n = len(seq)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    obs = ~np.isnan(D)
    near = np.zeros((n, n), bool)
    for i, j in pairs:
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                if 0 <= i + a < n and 0 <= j + b < n:
                    near[i + a, j + b] = near[j + b, i + a] = True
    G = graph_distance(n, pairs)
    cross = set(crossing)
    partner = {}
    for i, j in pairs:
        if (i, j) not in cross:
            partner[i], partner[j] = j, i
    loop, stack = [None] * n, [-1]                # the nested pair that encloses an unpaired nucleotide
    for k in range(n):
        if k in partner and partner[k] > k:
            stack.append(k)
        elif k in partner:
            stack.pop()
        else:
            loop[k] = stack[-1]
    paired = {k for p in pairs for k in p}
    out = []
    iu, ju = np.triu_indices(n, 6)
    for i, j in zip(iu, ju):
        if not obs[i, j] or near[i, j] or D[i, j] >= 8.0:
            continue
        g = G[i, j]
        if g <= 3:
            c = CLASSES[0]
        elif i not in paired and j not in paired and loop[i] == loop[j]:
            c = CLASSES[1]
        elif g <= 6:
            c = CLASSES[2]
        else:
            c = CLASSES[3]
        out.append((int(i), int(j), c))
    return out


def model_points(path, seq):
    """Representative-atom coordinates [n, 3] (NaN where absent) of the first chain of a PDB model."""
    n = len(seq)
    X = np.full((n, 3), np.nan)
    chain = None
    for line in Path(path).read_text().splitlines():
        if line.startswith('ATOM'):
            if chain is None:
                chain = line[21]
            if line[21] != chain:
                break
            k = int(line[22:26]) - 1
            if 0 <= k < n and line[12:16].strip() == ('C4' if seq[k] in 'AG' else 'C2'):
                X[k] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        elif line.startswith('TER') and chain is not None:
            break
    return X


def first_models(t, a):
    """{source: path of its first model} for one target, for the sources named on the command line."""
    out = {}
    if a.rcv_runs:
        man = Path(a.rcv_runs).expanduser() / t['id'] / 'metadata' / 'manifest.json'
        if man.exists():
            m = json.loads(man.read_text())
            if m.get('conformers'):
                out['RCV model 1'] = man.parents[1] / m['conformers'][0]['files']['pdb']
    for label, folder in (('Nucleo model 1, with alignment', a.nucleo_models),
                          ('Nucleo model 1, sequence alone', a.nucleo_single_models)):
        if folder:
            hits = sorted(Path(folder).expanduser().glob(f"{t['id']}/*/fleet_top_5_by_plddt/rank_01_pdb.pdb"))
            if hits:
                out[label] = hits[0]
    return out


def one(t, npz, ref):
    seq = t['sequence']
    n = len(seq)
    z = np.load(npz)
    p8 = z['p8'][:n, :n].astype(float)
    X, pairs, crossing = reference(ref, seq)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    obs = ~np.isnan(D)
    pset = set(pairs)
    near = np.zeros((n, n), bool)                     # a pair, or next to one in a helix
    for i, j in pairs:
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                if 0 <= i + a < n and 0 <= j + b < n:
                    near[i + a, j + b] = near[j + b, i + a] = True
    iu, ju = np.triu_indices(n, 6)
    cand = obs[iu, ju] & ~near[iu, ju]
    true_t = cand & (D[iu, ju] < 8.0)
    k = int(true_t.sum())
    out = {'n': n, 'pairs': len(pairs), 'crossing': len(crossing), 'tertiary': k}
    got = pairs_from_map(p8, seq)
    out['pair_recall'] = float(np.mean([p8[i, j] > 0.5 for i, j in pairs])) if pairs else None
    out['pair_f1'] = f1(got, pset)
    out['crossing_recall'] = float(np.mean([p8[i, j] > 0.5 for i, j in crossing])) if crossing else None
    if k:
        order = np.argsort(-np.where(cand, p8[iu, ju], -1.0))[:k]
        out['tertiary_precision_top_k'] = float(true_t[order].mean())
        out['tertiary_recall'] = float((p8[iu, ju][true_t] > 0.5).mean())
    # mean error of the expected distance where the experiment is below 20 A
    E = z['expected'][:n, :n].astype(float)
    sel = obs[iu, ju] & (D[iu, ju] < 20.0)
    out['distance_mae'] = float(np.abs(E[iu, ju][sel] - D[iu, ju][sel]).mean()) if sel.any() else None
    return out, pset


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--maps', required=True, help='folder with single/ and msa/ of tools/nucleo_trunk.py')
    ap.add_argument('--cache', default=str(HERE / 'cache'))
    ap.add_argument('--out', default=str(HERE / 'results' / 'distance_maps.json'))
    ap.add_argument('--rcv-runs', default='', help='an RCV run of compare.py: its first models are counted too')
    ap.add_argument('--nucleo-models', default='', help='folder with Nucleo models made here (with alignment)')
    ap.add_argument('--nucleo-single-models', default='', help='the same, made from the sequence alone')
    a = ap.parse_args()
    targets = json.loads((HERE / 'targets.json').read_text())['targets']
    rows = []
    def ref_of(t):                              # numbering by the bonds (compare.py, module text)
        f = Path(a.cache) / 'references_bonded' / f"{t['id']}.pdb"
        return f if f.exists() else Path(a.cache) / 'references' / f"{t['id']}.pdb"
    for t in targets:
        ref = ref_of(t)
        row = {'target': t['id'], 'length': t['length'], 'group': t['group'], 'origin': t['origin']}
        pset = None
        for mode in ('single', 'msa'):
            f = Path(a.maps).expanduser() / mode / f"{t['id']}.npz"
            if f.exists() and ref.exists():
                row[mode], pset = one(t, f, ref)
        if pset is not None:
            row['vienna_mfe_f1'] = f1(mfe_pairs(t['sequence']), pset)
            rows.append(row)
    # tertiary contacts by class, per source; only targets every source covers, so the columns compare
    per = {}                                      # source -> target -> class -> [found, all]
    for t in targets:
        ref = ref_of(t)
        if not ref.exists():
            continue
        seq = t['sequence']
        X, pairs, crossing = reference(ref, seq)
        contacts = tertiary_contacts(seq, X, pairs, crossing)
        found = {}
        for mode, label in (('single', 'Nucleo map, sequence alone'), ('msa', 'Nucleo map, with alignment')):
            f = Path(a.maps).expanduser() / mode / f"{t['id']}.npz"
            if f.exists():
                p8 = np.load(f)['p8'][:len(seq), :len(seq)].astype(float)
                found[label] = [p8[i, j] > 0.5 for i, j, _c in contacts]
        for label, path in first_models(t, a).items():
            M = model_points(path, seq)
            d = [np.linalg.norm(M[i] - M[j]) for i, j, _c in contacts]
            found[label] = [bool(v < 8.0) for v in d]              # NaN (atom absent) counts as not found
        for label, hit in found.items():
            cell = per.setdefault(label, {}).setdefault(t['id'], {c: [0, 0] for c in CLASSES})
            for (_i, _j, c), h in zip(contacts, hit):
                cell[c][0] += int(h)
                cell[c][1] += 1
    common = sorted(set.intersection(*[set(v) for v in per.values()])) if per else []
    classes = {label: {c: [sum(per[label][t][c][0] for t in common), sum(per[label][t][c][1] for t in common)]
                       for c in CLASSES} for label in per}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({'targets': rows, 'contact_classes': {'targets': common, 'found': classes,
                                                                            'per_target': per}}, indent=1))

    def mean(vals):
        vals = [v for v in vals if v is not None]
        return f'{np.mean(vals):.2f} (n={len(vals)})' if vals else '–'
    print(f"{'target':10s} {'nt':>4s} {'pairs':>5s} {'cross':>5s} {'tert':>5s} | {'MFE F1':>6s} | "
          f"{'single: pair F1':>15s} {'cross':>6s} {'tert P':>7s} | {'alignment: pair F1':>18s} {'cross':>6s} {'tert P':>7s}")
    for r in rows:
        def g(mode, key):
            v = (r.get(mode) or {}).get(key)
            return '   –' if v is None else f'{v:.2f}'
        any_ = r.get('single') or r.get('msa')
        print(f"{r['target']:10s} {r['length']:4d} {any_['pairs']:5d} {any_['crossing']:5d} {any_['tertiary']:5d} | "
              f"{r['vienna_mfe_f1']:6.2f} | {g('single', 'pair_f1'):>15s} {g('single', 'crossing_recall'):>6s} "
              f"{g('single', 'tertiary_precision_top_k'):>7s} | {g('msa', 'pair_f1'):>18s} {g('msa', 'crossing_recall'):>6s} "
              f"{g('msa', 'tertiary_precision_top_k'):>7s}")
    for name, rs in (('all', rows), ('natural', [r for r in rows if r['group'] == 'natural']),
                     ('synthetic', [r for r in rows if r['group'] == 'synthetic'])):
        print(f"\n{name}: ViennaRNA MFE pair F1 {mean([r['vienna_mfe_f1'] for r in rs])}")
        for mode in ('single', 'msa'):
            rr = [r[mode] for r in rs if mode in r]
            if rr:
                print(f"  {mode:6s} pair F1 {mean([x['pair_f1'] for x in rr])}, pairs found {mean([x['pair_recall'] for x in rr])}, "
                      f"crossing pairs found {mean([x['crossing_recall'] for x in rr])}, tertiary contacts: precision of the "
                      f"top K {mean([x.get('tertiary_precision_top_k') for x in rr])}, found {mean([x.get('tertiary_recall') for x in rr])}, "
                      f"distance error {mean([x['distance_mae'] for x in rr])} A")


    if classes:
        order = [l for l in ('RCV model 1', 'Nucleo map, sequence alone', 'Nucleo model 1, sequence alone',
                             'Nucleo map, with alignment', 'Nucleo model 1, with alignment') if l in classes]
        print(f"\nTertiary contacts of the experiment found, by class ({len(common)} targets that every source covers)")
        print(f"{'class':22s} {'n':>5s}  " + '  '.join(f'{l:>30s}' for l in order))
        for c in CLASSES + ('all',):
            cells = []
            for l in order:
                f, n = (classes[l][c] if c != 'all' else [sum(classes[l][k][0] for k in CLASSES), sum(classes[l][k][1] for k in CLASSES)])
                cells.append(f"{(f / n if n else float('nan')):30.2f}")
            n = classes[order[0]][c][1] if c != 'all' else sum(classes[order[0]][k][1] for k in CLASSES)
            print(f'{c:22s} {n:5d}  ' + '  '.join(cells))


if __name__ == '__main__':
    main()
