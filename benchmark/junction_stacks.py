"""Do two helices that follow one another on a strand stack? Experimental structures against RCV's models.

Where two helices meet at a junction, a bulge or an internal loop, the strand that leaves one and enters the
other holds L unpaired nucleotides. With L = 0 the two helices can continue each other like one helix with a nick
in the other strand (a flush coaxial stack), the commonest way in which RNA arranges its helices. This script
counts, by L, how often the two helix ends are stacked on each other

  in experimental structures   every chain of the template library (30-600 nt), from the stored base atoms
  in models of RCV             the conformations of benchmark runs (compare.py runs of CASP16, CASP17 and the
                               Nucleo evaluation set), each with the secondary structure of the model itself

and, for the targets of a run that have an experimental structure, connection by connection: is a stack of the
experiment also in the model?

Two helix ends count as stacked when the centres of their last base pairs are within 6.5 A and each helix points
at the other (cosine above 0.5 between its axis direction at the end and the line to the other centre). A base
centre is the mean of C2, C4 and C6; consecutive pairs inside a helix pass this test, which calibrates it.

    python benchmark/junction_stacks.py library
    python benchmark/junction_stacks.py runs benchmark/casp16/runs_v077 [more runs] [--references casp16]
    python benchmark/junction_stacks.py draws benchmark/casp17/runs_v077 --cutoff 2026-04-27
"""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
RING = ('C2', 'C4', 'C6')
MAX_D, MIN_COS = 6.5, 0.5
BINS = ((0, 0, '0 (flush)'), (1, 1, '1'), (2, 2, '2'), (3, 5, '3-5'), (6, 10 ** 6, '6 or more'))


def stems_of(nested):
    """Helices of at least two stacked pairs: lists of pairs (i, j), i ascending."""
    from rnafold3d.fold import stems_from_pairs
    return [s for s in stems_from_pairs(sorted(nested)) if len(s) >= 2]


def connections(stems):
    """[(end A, end B, L, degree)]: two helix ends joined by a strand of L unpaired nucleotides (nucleotides of
    isolated pairs count as unpaired). An end is (stem index, 0 for the outer end or 1 for the inner end).
    degree: the number of helices around the loop the strand belongs to (2: bulge or internal loop)."""
    owner = {}                                    # residue -> (stem, position in the stem)
    for h, s in enumerate(stems):
        for k, (i, j) in enumerate(s):
            owner[i] = owner[j] = (h, k)
    last = {h: len(s) - 1 for h, s in enumerate(stems)}
    top = max(owner) if owner else -1

    def end_of(r):                                # the helix end a terminal residue belongs to, or None
        h, k = owner[r]
        return (h, 0) if k == 0 else (h, 1) if k == last[h] else None
    out = []
    for h, s in enumerate(stems):
        (i0, j0), (i1, j1) = s[0], s[-1]
        # strands leaving this helix towards higher residue numbers: from j0 (outer end) and from i1 (inner end)
        for start, end in ((j0, (h, 0)), (i1, (h, 1))):
            r, L = start + 1, 0
            while r not in owner and r <= top:
                r += 1
                L += 1
            if r in owner and owner[r][0] != h and end_of(r) is not None:
                out.append((end, end_of(r), L))
    # degree of the loop: helices that share it = connected ends through strands
    graph = collections.defaultdict(set)
    for a, b, _L in out:
        graph[a].add(b)
        graph[b].add(a)

    def loop_size(e):
        seen, todo = {e}, [e]
        while todo:
            for x in graph[todo.pop()]:
                if x not in seen:
                    seen.add(x)
                    todo.append(x)
        return len(seen)
    return [(a, b, L, loop_size(a)) for a, b, L in out]


def end_geometry(stems, centre):
    """{end: (centre of its last pair, unit vector pointing out of the helix)} for ends whose atoms exist."""
    geo = {}
    for h, s in enumerate(stems):
        for e, ((i, j), (i2, j2)) in enumerate(((s[0], s[1]), (s[-1], s[-2]))):
            pts = [centre[i], centre[j], centre[i2], centre[j2]]
            if any(np.isnan(p[0]) for p in pts):
                continue
            c = 0.5 * (pts[0] + pts[1])
            v = c - 0.5 * (pts[2] + pts[3])
            geo[(h, e)] = (c, v / (np.linalg.norm(v) + 1e-9))
    return geo


def is_stacked(ga, gb):
    d = gb[0] - ga[0]
    dist = float(np.linalg.norm(d))
    return dist < MAX_D and float(d @ ga[1]) / dist > MIN_COS and float(-d @ gb[1]) / dist > MIN_COS


def calibration(stems, centre):
    """Share of the consecutive pairs inside helices that the test calls stacked (should be near 1)."""
    ok = n = 0
    for s in stems:
        for a, b, c in zip(s, s[1:], s[2:]):
            pts = [centre[x] for p in (a, b, c) for x in p]
            if any(np.isnan(p[0]) for p in pts):
                continue
            c1, c2, c3 = 0.5 * (pts[0] + pts[1]), 0.5 * (pts[2] + pts[3]), 0.5 * (pts[4] + pts[5])
            v = (c2 - c1) / (np.linalg.norm(c2 - c1) + 1e-9)
            d = c3 - c2
            dist = float(np.linalg.norm(d))
            n += 1
            ok += dist < MAX_D and float(d @ v) / dist > MIN_COS
    return ok, n


def analyse(n, pairs, centre):
    """[(L, degree, stacked, key)] for the connections of a structure; key identifies the connection by the
    residues of its two end pairs."""
    from rnafold3d.annotate import nested_subset
    nested, _cross = nested_subset(sorted(pairs))
    stems = stems_of(nested)
    geo = end_geometry(stems, centre)
    rows = []
    for a, b, L, deg in connections(stems):
        if a in geo and b in geo:
            pa = stems[a[0]][0 if a[1] == 0 else -1]
            pb = stems[b[0]][0 if b[1] == 0 else -1]
            rows.append((L, deg, is_stacked(geo[a], geo[b]), (pa, pb)))
    return rows, calibration(stems, centre)


def centres_from_pdb(path, n):
    """Base centres [n, 3] (NaN where absent) and residues of the first chain of a PDB file (numbers 1..n)."""
    atoms, chain = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('ATOM'):
            if chain is None:
                chain = line[21]
            if line[21] != chain:
                break
            atoms.setdefault(int(line[22:26]) - 1, {})[line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elif line.startswith('TER') and chain is not None:
            break
    cen = np.full((n, 3), np.nan)
    for k, a in atoms.items():
        if 0 <= k < n and all(x in a for x in RING):
            cen[k] = np.mean([a[x] for x in RING], axis=0)
    return cen, atoms


def pairs_of_atoms(atoms, seq):
    from types import SimpleNamespace
    from rnafold3d.annotate import canonical_pairs
    objs = [SimpleNamespace(index=k, base=seq[k], atoms=a) for k, a in sorted(atoms.items()) if 0 <= k < len(seq)]
    return [(i, j) for i, j, _t in canonical_pairs(objs)]


def table(title, rows):
    print(f'\n{title}')
    print(f"{'unpaired nucleotides between':30s} {'connections':>11s} {'stacked':>8s}   by loop: two helices | three | four or more")
    for lo, hi, name in BINS:
        rs = [r for r in rows if lo <= r[0] <= hi]
        if not rs:
            continue
        cells = []
        for test in (lambda d: d == 2, lambda d: d == 3, lambda d: d >= 4):
            sub = [r for r in rs if test(r[1])]
            cells.append(f"{np.mean([r[2] for r in sub]):.2f} (n={len(sub)})" if sub else '–')
        print(f"{name:30s} {len(rs):11d} {np.mean([r[2] for r in rs]):8.2f}   {' | '.join(cells)}")


def cmd_library(a):
    from rnafold3d.templates import load_library
    lib = load_library()
    rows, cal = [], [0, 0]
    used = 0
    for k, m in enumerate(lib.meta):
        n = int(lib.off[k + 1] - lib.off[k])
        if not a.min_len <= n <= a.max_len or m.get('dated'):
            continue
        X = np.stack([lib.chain_xyz(k, x) for x in RING])            # [3 atoms, n, 3]
        cen = X.mean(axis=0)
        cen[np.isnan(X).any(axis=(0, 2))] = np.nan
        r, (ok, tot) = analyse(n, lib.chain_pairs(k), cen)
        rows += r
        cal[0] += ok
        cal[1] += tot
        used += 1
    print(f'{used} library chains of {a.min_len}-{a.max_len} nt; calibration: {cal[0] / max(1, cal[1]):.3f} of {cal[1]} '
          f'consecutive pairs inside helices pass the stacking test')
    table('Experimental structures (template library)', rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({'chains': used, 'rows': [(int(L), int(d), bool(s)) for L, d, s, _k in rows]}))


def references_of(name):
    """{target id: (sequence, reference path)} of a benchmark set."""
    out = {}
    if name == 'nucleo_eval':
        for t in json.loads((HERE / 'nucleo_eval' / 'targets.json').read_text())['targets']:
            f = HERE / 'nucleo_eval' / 'cache' / 'references_bonded' / f"{t['id']}.pdb"
            if f.exists():
                out[t['id']] = (t['sequence'], f)
    else:
        for t in json.loads((HERE / name / 'targets.json').read_text()):
            f = HERE / name / 'cache' / 'references' / f"{t['id']}.pdb"
            if f.exists():
                out[t['id']] = (t['sequence'], f)
    return out


def cmd_runs(a):
    refs = references_of(a.references) if a.references else {}
    model_rows, first_rows, exp_rows, matched = [], [], [], []
    cal = [0, 0]
    for run in a.runs:
        for man_f in sorted(Path(run).glob('*/metadata/manifest.json')):
            man = json.loads(man_f.read_text())
            tid = man_f.parents[1].name
            seq = man['input']['sequence']
            n = len(seq)
            keys_exp = None
            if tid in refs and refs[tid][0] == seq:
                cen, atoms = centres_from_pdb(refs[tid][1], n)
                r, _c = analyse(n, pairs_of_atoms(atoms, seq), cen)
                exp_rows += r
                keys_exp = {k: (L, d, s) for L, d, s, k in r}
            for ci, c in enumerate(man['conformers'][:5]):
                cen, atoms = centres_from_pdb(man_f.parents[1] / c['files']['pdb'], n)
                r, (ok, tot) = analyse(n, pairs_of_atoms(atoms, seq), cen)
                cal[0] += ok
                cal[1] += tot
                tagged = [(L, d, s, k, bool(c.get('template'))) for L, d, s, k in r]
                model_rows += tagged
                if ci == 0:
                    first_rows += tagged
                    if keys_exp is not None:
                        got = {k: s for _L, _d, s, k in r}
                        for k, (L, d, s) in keys_exp.items():
                            if k in got:
                                matched.append((L, d, s, got[k], bool(c.get('template')), tid))
    print(f'calibration on the models: {cal[0] / max(1, cal[1]):.3f} of {cal[1]} consecutive pairs inside helices pass')
    for name, test in (('all', lambda r: True), ('built without a template', lambda r: not r[4]),
                       ('built from a template', lambda r: r[4])):
        rs = [r for r in model_rows if test(r)]
        if rs:
            table(f'RCV models, five per target, {name}', rs)
    if exp_rows:
        table(f'Experimental structures of the same targets ({a.references})', exp_rows)
    if matched:
        print('\nThe same connection in the experiment and in RCV model 1 (both have the two helices):')
        print(f"{'unpaired between':18s} {'model 1 from':14s} {'n':>4s} {'stacked in experiment':>22s} {'of these, stacked in the model':>31s} "
              f"{'not stacked in exp., stacked in model':>38s}")
        for lo, hi, name in BINS:
            for tname, test in (('no template', lambda m: not m[4]), ('a template', lambda m: m[4])):
                ms = [m for m in matched if lo <= m[0] <= hi and test(m)]
                if not ms:
                    continue
                st = [m for m in ms if m[2]]
                ns = [m for m in ms if not m[2]]
                print(f"{name:18s} {tname:14s} {len(ms):4d} {len(st):22d} "
                      f"{(str(sum(m[3] for m in st)) + ' of ' + str(len(st))) if st else '–':>31s} "
                      f"{(str(sum(m[3] for m in ns)) + ' of ' + str(len(ns))) if ns else '–':>38s}")
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out).write_text(json.dumps({
            'models': [(int(L), int(d), bool(s), bool(t)) for L, d, s, _k, t in model_rows],
            'matched': [(int(L), int(d), bool(se), bool(sm), bool(t), tid) for L, d, se, sm, t, tid in matched]}))


def port_geometry(centre, a, b, partner):
    """(centre of the pair a-b, unit vector out of its helix towards the junction) or None; the helix continues
    with the pair (a + 1, b - 1)."""
    if partner.get(a + 1) != b - 1:
        return None
    pts = [centre[a], centre[b], centre[a + 1], centre[b - 1]]
    if any(np.isnan(p[0]) for p in pts):
        return None
    c = 0.5 * (pts[0] + pts[1])
    v = c - 0.5 * (pts[2] + pts[3])
    return c, v / (np.linalg.norm(v) + 1e-9)


def cmd_draws(a):
    """For the flush connections of the junctions in RCV's first models: how often the library junctions the
    engine draws from are stacked there (weighted as the engine draws them), and how often the five models are."""
    from rnafold3d import motifs as M
    from rnafold3d.annotate import dotbracket_to_pairs
    from rnafold3d.templates import load_library, homologs
    lib = load_library()
    lib_centre = {}

    def centre_of(k):
        if k not in lib_centre:
            X = np.stack([lib.chain_xyz(k, x) for x in RING])
            c = X.mean(axis=0)
            c[np.isnan(X).any(axis=(0, 2))] = np.nan
            lib_centre[k] = c
        return lib_centre[k]
    rows = []
    for run in a.runs:
        for man_f in sorted(Path(run).glob('*/metadata/manifest.json')):
            man = json.loads(man_f.read_text())
            tid = man_f.parents[1].name
            seq = man['input']['sequence']
            n = len(seq)
            confs = [c for c in man['conformers'][:5] if not c.get('template')]
            if not confs:
                continue
            allowed = lib.allowed(a.cutoff or None) & ~homologs(seq, lib)
            models = []
            for c in confs:
                cen, _atoms = centres_from_pdb(man_f.parents[1] / c['files']['pdb'], n)
                dbn = ''.join(ch if ch in '().' else '.' for ch in c['secondary_structure'])
                pairs = [(i - 1, j - 1) for i, j in dotbracket_to_pairs(dbn)]
                models.append((cen, pairs))
            pairs = models[0][1]
            partner = {}
            for i, j in pairs:
                partner[i], partner[j] = j, i
            for Jq in M.junctions(pairs):
                h = len(Jq['ports'])
                cands = M.candidates(seq, Jq, lib, allowed)
                for m in range(h):
                    if Jq['strands'][m] != 0 or h == 1:
                        continue
                    m2 = (m + 1) % h
                    # in the models that have this junction: stacked?
                    got = []
                    for cen, prs in models:
                        pp = {}
                        for i, j in prs:
                            pp[i], pp[j] = j, i
                        ga = port_geometry(cen, *Jq['ports'][m], pp) if pp.get(Jq['ports'][m][0]) == Jq['ports'][m][1] else None
                        gb = port_geometry(cen, *Jq['ports'][m2], pp) if pp.get(Jq['ports'][m2][0]) == Jq['ports'][m2][1] else None
                        if ga and gb:
                            got.append(is_stacked(ga, gb))
                    if not got:
                        continue
                    exp, wsum, nc = 0.0, 0.0, 0
                    if cands:
                        sims = np.array([c[0] for c in cands])
                        w = np.exp(4.0 * (sims - sims.max()))
                        for (sim, k, Jl, r), wk in zip(cands, w):
                            lp = {}
                            for i, j in M.library_nested(lib, k):
                                lp[i], lp[j] = j, i
                            cen = centre_of(k)
                            ga = port_geometry(cen, *Jl['ports'][(m + r) % h], lp)
                            gb = port_geometry(cen, *Jl['ports'][(m2 + r) % h], lp)
                            if ga and gb:
                                exp += wk * is_stacked(ga, gb)
                                wsum += wk
                                nc += 1
                    rows.append({'target': tid, 'helices': h, 'strands': Jq['strands'], 'ports': Jq['ports'][m] + Jq['ports'][m2],
                                 'candidates': len(cands), 'measured': nc, 'library_stacked': exp / wsum if wsum else None,
                                 'models': len(got), 'models_stacked': float(np.mean(got))})
    print(f"{'target':9s} {'helices':>7s} {'strands':16s} {'library junctions':>17s} {'stacked in them':>16s} {'models':>7s} {'stacked':>8s}")
    for r in rows:
        ls = '–' if r['library_stacked'] is None else f"{r['library_stacked']:.2f}"
        print(f"{r['target']:9s} {r['helices']:7d} {str(r['strands']):16s} {r['candidates']:17d} {ls:>16s} {r['models']:7d} {r['models_stacked']:8.2f}")
    with_lib = [r for r in rows if r['library_stacked'] is not None]
    if with_lib:
        print(f"\n{len(with_lib)} flush connections with library junctions: stacked in the junctions the engine draws from "
              f"{np.mean([r['library_stacked'] for r in with_lib]):.2f}, in the models {np.mean([r['models_stacked'] for r in with_lib]):.2f}")
    none = [r for r in rows if r['library_stacked'] is None]
    if none:
        print(f"{len(none)} flush connections without a library junction of that shape: stacked in the models "
              f"{np.mean([r['models_stacked'] for r in none]):.2f}")
    if a.out:
        Path(a.out).write_text(json.dumps(rows, indent=1, default=str))


def _spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 4 or np.std(x) == 0 or np.std(y) == 0:
        return None
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def cmd_dev(a):
    """Development chains with every candidate of a run (benchmark/dev_templates.py, save_candidates): are the
    candidates that have the flush stacks of the experiment the more accurate ones?"""
    import csv
    sys.path.insert(0, str(HERE))
    from shape_descriptors import tm
    runs = HERE / 'runs' / 'dev_templates' / a.label
    samples = HERE / 'data' / 'samples'
    lines, per_chain = [], []
    exp_all, cand_all = [], []
    for d in sorted(runs.iterdir()):
        ref = samples / d.name / 'reference.pdb'
        cdir = d / 'candidates'
        if not ref.exists() or not cdir.exists():
            continue
        man = json.loads((d / 'metadata' / 'manifest.json').read_text())
        seq = man['input']['sequence']
        n = len(seq)
        has_template = bool((man['input'].get('templates') or {}).get('hits'))
        if has_template and not a.with_templates:
            continue
        cen, atoms = centres_from_pdb(ref, n)
        rows, _cal = analyse(n, pairs_of_atoms(atoms, seq), cen)
        exp = {k: (L, deg, s) for L, deg, s, k in rows}
        exp_all += [(L, deg, s) for L, deg, s, _k in rows]
        flush_stacked = [k for k, (L, _d, s) in exp.items() if L == 0 and s]
        flush_open = [k for k, (L, _d, s) in exp.items() if L == 0 and not s]
        scores = {int(r['trajectory']): r for r in csv.DictReader((d / 'metadata' / 'scores.csv').open())}
        cands = []
        for p in sorted(cdir.glob('traj_*.pdb')):
            k = int(p.stem.split('_')[1])
            if k not in scores or not scores[k].get('total_score'):
                continue
            ccen, catoms = centres_from_pdb(p, n)
            crow, _c = analyse(n, pairs_of_atoms(catoms, seq), ccen)
            got = {kk: s for _L, _d, s, kk in crow}
            cand_all += [(L, deg, s) for L, deg, s, _k in crow]
            have = [got[kk] for kk in flush_stacked if kk in got]
            wrong = [got[kk] for kk in flush_open if kk in got]
            cands.append({'traj': k, 'tm': tm(p, ref), 'score': float(scores[k]['total_score']),
                          'stacks_present': len(have), 'stacks_made': int(sum(have)),
                          'open_present': len(wrong), 'open_stacked': int(sum(wrong))})
        if not cands:
            continue
        per_chain.append({'id': d.name, 'n': n, 'template': has_template, 'flush_stacked_exp': len(flush_stacked),
                          'flush_open_exp': len(flush_open), 'candidates': cands})
        usable = [c for c in cands if c['stacks_present']]
        line = f"{d.name:8s} {n:4d} nt  flush connections in the experiment: {len(flush_stacked)} stacked, {len(flush_open)} not; "
        if usable:
            frac = [c['stacks_made'] / c['stacks_present'] for c in usable]
            all_ = [c['tm'] for c in usable if c['stacks_made'] == c['stacks_present']]
            none = [c['tm'] for c in usable if c['stacks_made'] == 0]
            rho = _spearman(frac, [c['tm'] for c in usable])
            line += (f"candidates with all these stacks {len(all_)} (TM {np.mean(all_):.3f})" if all_ else 'no candidate with all these stacks') \
                + (f", with none {len(none)} (TM {np.mean(none):.3f})" if none else '') \
                + (f"; rank correlation {rho:+.2f}" if rho is not None else '')
        lines.append(line)
    print('\n'.join(lines))
    table('Experimental structures of these chains', [(L, d, s, None) for L, d, s in exp_all])
    table('All candidates of RCV', [(L, d, s, None) for L, d, s in cand_all])
    # pooled within-chain comparison: candidates with all experimental flush stacks against those with none
    diffs, rhos = [], []
    for ch in per_chain:
        usable = [c for c in ch['candidates'] if c['stacks_present']]
        all_ = [c['tm'] for c in usable if c['stacks_made'] == c['stacks_present']]
        none = [c['tm'] for c in usable if c['stacks_made'] == 0]
        if all_ and none:
            diffs.append((ch['id'], float(np.mean(all_) - np.mean(none)), len(all_), len(none)))
        rho = _spearman([c['stacks_made'] / c['stacks_present'] for c in usable], [c['tm'] for c in usable]) if usable else None
        if rho is not None:
            rhos.append(rho)
    if diffs:
        print(f"\nChains that have candidates of both kinds ({len(diffs)}): TM-score with all flush stacks of the experiment minus "
              f"with none: mean {np.mean([d[1] for d in diffs]):+.3f}; per chain " + ', '.join(f"{i} {v:+.3f} ({a_}/{b_})" for i, v, a_, b_ in diffs))
    if rhos:
        print(f"Rank correlation of the share of these stacks with the TM-score inside a chain: mean {np.mean(rhos):+.2f} over "
              f"{len(rhos)} chains, positive in {sum(r > 0 for r in rhos)}")
    # the first model against the candidate set
    first, best_with = [], []
    for ch in per_chain:
        cs = sorted(ch['candidates'], key=lambda c: c['score'])
        usable = [c for c in cs if c['stacks_present']]
        if not usable:
            continue
        first.append(cs[0]['tm'])
        ok = [c for c in usable if c['stacks_made'] == c['stacks_present']]
        best_with.append(ok[0]['tm'] if ok else cs[0]['tm'])
    if first:
        print(f"Chains with a flush stack in the experiment ({len(first)}): best-scored candidate {np.mean(first):.3f}; best-scored "
              f"candidate among those with all the experiment's flush stacks (an oracle filter) {np.mean(best_with):.3f}")
    Path(a.out or (HERE / 'runs' / f'junction_stacks_dev_{a.label}.json')).write_text(json.dumps(per_chain))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='command', required=True)
    li = sub.add_parser('library')
    li.add_argument('--min-len', type=int, default=30)
    li.add_argument('--max-len', type=int, default=600)
    li.add_argument('--out', default=str(HERE / 'runs' / 'junction_stacks_library.json'))
    ru = sub.add_parser('runs')
    ru.add_argument('runs', nargs='+')
    ru.add_argument('--references', default='', choices=['', 'casp16', 'casp17', 'nucleo_eval'])
    ru.add_argument('--out', default='')
    dr = sub.add_parser('draws')
    dr.add_argument('runs', nargs='+')
    dr.add_argument('--cutoff', default='', help='the template date of the runs (YYYY-MM-DD)')
    dr.add_argument('--out', default='')
    dv = sub.add_parser('dev')
    dv.add_argument('--label', default='all075')
    dv.add_argument('--with-templates', action='store_true', help='also the chains for which the run found a template')
    dv.add_argument('--out', default='')
    a = ap.parse_args()
    {'library': cmd_library, 'runs': cmd_runs, 'draws': cmd_draws, 'dev': cmd_dev}[a.command](a)


if __name__ == '__main__':
    main()
