"""Where base pairs can come from without a neural network, against the experiment and against Nucleo's maps.

For the targets of the three blind sets (CASP16, CASP17 targets with a released structure, the Nucleo evaluation
set) the canonical base pairs of the experimental structure are compared with

  mfe        the minimum-free-energy structure of ViennaRNA, where the RCV engine starts
  pk         the engine's own pseudoknot hypothesis (pseudoknots.py; one crossing helix, off by default)
  family     the consensus structure of the target's Rfam family, laid onto the target by Infernal's `cmalign`
             (with the pseudoknots the family's seed alignment annotates); the rest of the chain is left unpaired
  family+mfe the same pairs kept fixed, the rest folded by ViennaRNA
  nucleo     the distance maps of Nucleo's trunk (benchmark/nucleo_eval/distance_maps.py), where they were made

A family model that was built after the target's structure was released may have been revised with that
structure; such a pair of family and target is marked `late` and left out of the means.

    RNAFOLD3D_INFERNAL=... RNAFOLD3D_RFAM=... python benchmark/pair_sources.py \
        [--maps ~/.rcv/benchmarks/nucleo/runs/trunk] [--out benchmark/runs/pair_sources.json]

With --structures-out the structures of the Nucleo evaluation targets are also written as dot-bracket files
(<folder>/experiment/<target>.dbn: the pairs of the experiment, an upper bound; <folder>/family/<target>.dbn: the
family structure with the rest folded), for `benchmark/nucleo_eval/compare.py run --structures`.

Needs Infernal, Rfam.cm and Rfam.seed.gz (the seed alignments of the same Rfam release) in the Rfam folder.
"""
from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(HERE / 'nucleo_eval'))
CASP16_CUTOFF = '2024-05-01'          # the day the first CASP16 RNA target was issued
CASP17_CUTOFF = '2026-04-27'


def targets():
    """[{'set', 'id', 'sequence', 'reference' (Path or None), 'blind_from'}]: blind_from is the day from which
    information about the structure could exist (the release of the structure, or the start of the experiment)."""
    out = []
    for t in json.loads((HERE / 'casp16' / 'targets.json').read_text()):
        out.append({'set': 'casp16', 'id': t['id'], 'sequence': t['sequence'],
                    'reference': HERE / 'casp16' / 'cache' / 'references' / f"{t['id']}.pdb",
                    'blind_from': CASP16_CUTOFF})
    for t in json.loads((HERE / 'casp17' / 'targets.json').read_text()):
        ref = HERE / 'casp17' / 'cache' / 'references' / f"{t['id']}.pdb"       # PDB references only, no stand-ins
        out.append({'set': 'casp17', 'id': t['id'], 'sequence': t['sequence'], 'reference': ref,
                    'blind_from': CASP17_CUTOFF})
    for t in json.loads((HERE / 'nucleo_eval' / 'targets.json').read_text())['targets']:
        ref = HERE / 'nucleo_eval' / 'cache' / 'references_bonded' / f"{t['id']}.pdb"     # numbering by the bonds
        if not ref.exists():
            ref = HERE / 'nucleo_eval' / 'cache' / 'references' / f"{t['id']}.pdb"
        out.append({'set': 'nucleo_eval', 'id': t['id'], 'sequence': t['sequence'], 'reference': ref,
                    'blind_from': t['release']})
    return [t for t in out if t['reference'].exists()]


def f1(got, truth):
    got, truth = set(got), set(truth)
    return 2 * len(got & truth) / (len(got) + len(truth)) if got or truth else None


def found(got, truth):
    truth = set(truth)
    return len(set(got) & truth) / len(truth) if truth else None


def dot_bracket(n, nested, crossing):
    """Dot-bracket with the nested pairs as ( ) and as many crossing pairs as the bracket kinds allow."""
    from rnafold3d.annotate import pairs_to_dotbracket
    pairs = sorted(set(nested))
    used = {k for p in pairs for k in p}
    for p in sorted(set(crossing) - set(nested)):
        if p[0] in used or p[1] in used:          # a nucleotide has one partner
            continue
        used.update(p)
        try:
            pairs_to_dotbracket(n, pairs + [p], offset=0)
        except ValueError:                        # more pseudoknot levels than bracket kinds: leave this pair out
            continue
        pairs.append(p)
    # the nested pairs first, so that they take the round brackets
    order = sorted(set(nested)) + [p for p in pairs if p not in set(nested)]
    chars = ['.'] * n
    levels, brackets = [], ('()', '[]', '{}', '<>')
    for i, j in order:
        lvl = next((k for k, got in enumerate(levels) if all(not (a < i < b < j or i < a < j < b) for a, b in got)), None)
        if lvl is None:
            levels.append([])
            lvl = len(levels) - 1
        if lvl >= len(brackets):
            continue
        levels[lvl].append((i, j))
        chars[i], chars[j] = brackets[lvl]
    return ''.join(chars)


def write_structures(folder, t, pairs, crossing, c):
    from rnafold3d import family as FAM
    from rnafold3d.annotate import nested_subset
    seq = t['sequence']
    nested, _removed = nested_subset(sorted(pairs))
    for kind, (ne, cr) in (('experiment', (nested, [p for p in pairs if p not in set(nested)])),
                           ('family', (FAM.complete_structure(seq, c['nested'], unpaired=[k for p in c['crossing'] for k in p]),
                                       c['crossing']) if c else (None, None))):
        if ne is None:
            continue
        d = Path(folder) / kind
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{t['id']}.dbn").write_text(f">{t['id']} {kind}\n{seq}\n{dot_bracket(len(seq), ne, cr)}\n")


def row_of(t, fam, a):
    from distance_maps import reference, mfe_pairs, pairs_from_map
    from rnafold3d import pseudoknots as PK
    from rnafold3d import family as FAM
    seq = t['sequence']
    _X, pairs, crossing = reference(t['reference'], seq)
    row = {'set': t['set'], 'target': t['id'], 'length': len(seq), 'pairs': len(pairs), 'crossing': len(crossing)}

    def put(name, got):
        row[name] = {'n': len(got), 'f1': f1(got, pairs), 'crossing_found': found(got, crossing)}
    mfe = mfe_pairs(seq)
    put('mfe', mfe)
    ph = PK.hypothesis(seq)
    put('pk', sorted(set(ph['pairs']) | set(ph['restraints'])) if ph else mfe)
    row['pk']['changed'] = ph is not None
    c = fam.get((t['set'], t['id']))
    if a.structures_out and t['set'] == 'nucleo_eval':
        write_structures(a.structures_out, t, pairs, crossing, c)
    if c is not None:
        row['family'] = {'accession': c['accession'], 'name': c['family'], 'built': c['built'],
                         'late': c['built'] >= t['blind_from'], 'coverage': c['coverage'],
                         'consensus_crossing': len(c['crossing'])}
        got = sorted(set(c['nested']) | set(c['crossing']))
        row['family'].update({'n': len(got), 'f1': f1(got, pairs), 'crossing_found': found(got, crossing)})
        full = FAM.complete_structure(seq, c['nested'], unpaired=[k for p in c['crossing'] for k in p])
        got2 = sorted(set(full) | set(c['crossing']))
        row['family_mfe'] = {'n': len(got2), 'f1': f1(got2, pairs), 'crossing_found': found(got2, crossing)}
    if a.maps:
        for mode in ('single', 'msa'):
            f = Path(a.maps).expanduser() / mode / f"{t['id']}.npz"
            if t['set'] == 'nucleo_eval' and f.exists():
                n = len(seq)
                p8 = np.load(f)['p8'][:n, :n].astype(float)
                got = pairs_from_map(p8, seq)
                row[f'nucleo_{mode}'] = {'n': len(got), 'f1': f1(got, pairs),
                                         'crossing_found': float(np.mean([p8[i, j] > 0.5 for i, j in crossing])) if crossing else None}
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--maps', default='', help='folder with single/ and msa/ of the Nucleo trunk tool')
    ap.add_argument('--out', default=str(HERE / 'runs' / 'pair_sources.json'))
    ap.add_argument('--structures-out', default='', help='also write dot-bracket files of the evaluation targets here')
    a = ap.parse_args()
    from rnafold3d import family as FAM
    ts = targets()
    br = FAM.Bridge(None)
    fam = {}
    for t in ts:
        try:
            c = br.consensus(t['sequence'])
        except FAM.FamilyError as exc:
            print(f"{t['set']}:{t['id']}: {exc}", file=sys.stderr)
            c = None
        if c is not None:
            fam[(t['set'], t['id'])] = c
    rows = [row_of(t, fam, a) for t in ts]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps({'made': datetime.date.today().isoformat(), 'rows': rows}, indent=1))

    def v(r, name, key='f1'):
        x = (r.get(name) or {}).get(key)
        return '   –' if x is None else f'{x:.2f}'
    print(f"{'target':22s} {'nt':>4s} {'pairs':>5s} {'cross':>5s} | {'mfe':>5s} {'pk':>5s} | {'family':24s} {'built':10s} "
          f"{'F1':>5s} {'+mfe':>5s} {'cross':>5s} | {'nucleo single':>13s} {'alignment':>9s}")
    for r in rows:
        fm = r.get('family') or {}
        print(f"{r['set'] + ':' + r['target']:22s} {r['length']:4d} {r['pairs']:5d} {r['crossing']:5d} | {v(r, 'mfe'):>5s} {v(r, 'pk'):>5s} | "
              f"{(fm.get('name', '') + (' (late)' if fm.get('late') else ''))[:24]:24s} {fm.get('built', ''):10s} {v(r, 'family'):>5s} "
              f"{v(r, 'family_mfe'):>5s} {v(r, 'family', 'crossing_found'):>5s} | {v(r, 'nucleo_single'):>13s} {v(r, 'nucleo_msa'):>9s}")

    def mean(vals):
        vals = [x for x in vals if x is not None]
        return f'{np.mean(vals):.2f} (n={len(vals)})' if vals else '–'
    print(f"\nall {len(rows)} targets: pair F1 mfe {mean([r['mfe']['f1'] for r in rows])}, with the pseudoknot hypothesis "
          f"{mean([r['pk']['f1'] for r in rows])} ({sum(r['pk']['changed'] for r in rows)} changed); crossing pairs found by it "
          f"{mean([r['pk']['crossing_found'] for r in rows])}")
    ok = [r for r in rows if 'family' in r and not r['family']['late']]
    late = [r for r in rows if 'family' in r and r['family']['late']]
    for name, rs in ((f'in a family built before the structure was known ({len(ok)})', ok),
                     (f'in a family built later ({len(late)}), not counted', late)):
        if rs:
            print(f"{name}: pair F1 mfe {mean([r['mfe']['f1'] for r in rs])}, family {mean([r['family']['f1'] for r in rs])}, "
                  f"family+mfe {mean([r['family_mfe']['f1'] for r in rs])}; crossing pairs found: family "
                  f"{mean([r['family']['crossing_found'] for r in rs])}, pseudoknot hypothesis {mean([r['pk']['crossing_found'] for r in rs])}")
    both = [r for r in rows if 'nucleo_single' in r]
    if both:
        print(f"targets with Nucleo maps ({len(both)}): pair F1 mfe {mean([r['mfe']['f1'] for r in both])}, pk "
              f"{mean([r['pk']['f1'] for r in both])}, Nucleo single {mean([r['nucleo_single']['f1'] for r in both])}, with alignment "
              f"{mean([r['nucleo_msa']['f1'] for r in both])}; crossing found: pk {mean([r['pk']['crossing_found'] for r in both])}, "
              f"Nucleo single {mean([r['nucleo_single']['crossing_found'] for r in both])}, alignment "
              f"{mean([r['nucleo_msa']['crossing_found'] for r in both])}")


if __name__ == '__main__':
    main()
