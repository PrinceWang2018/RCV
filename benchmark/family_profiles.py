"""The family profiles of rnafold3d/profiles.py, measured: against Infernal, on the leave-one-out set, on the targets.

  library   for the queries of benchmark/template_selection.py (library chains released since a date, each against
            the chains released before it, its own entry excluded): the alignments the profiles give ->
            a file for `template_selection.py run --family`, as benchmark/rfam_bridge.py library does with Infernal
  targets   for every target of the three blind sets: its family by profile, the library chains aligned to it and
            the first template before and after the rule; alignments -> <out>/<set>/<target>.json for the
            benchmark scripts (--alignments), although `--set family=profiles` does the same inside the engine
  agree     for the queries that Infernal puts into a family (rfam_bridge/library_queries.tbl): is the family
            the same, and how many of the columns of `cmalign` are put on the same residue (needs Infernal;
            the consensus columns of the two differ, so the comparison is made on aligned residue pairs of the
            query with the chains of the library, which both methods give)

    python benchmark/family_profiles.py library --out benchmark/runs/family_profiles/library_alignments.json
    python benchmark/family_profiles.py library --with-infernal --out benchmark/runs/family_profiles/library_alignments_auto.json
    python benchmark/family_profiles.py targets --out benchmark/runs/family_profiles/targets
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
SUPPLEMENT = HERE / 'data' / 'pdb_rna_dated_v2.npz'


def profiles(a):
    from rnafold3d import profiles as PR
    p = PR.load(a.profiles or None)
    if p is None:
        sys.exit('no profile file (tools/build_family_profiles.py)')
    return p


def all_targets():
    out = []
    for t in json.loads((HERE / 'casp16' / 'targets.json').read_text()):
        out.append(('casp16', t['id'], t['sequence'], '2024-05-01'))
    for t in json.loads((HERE / 'casp17' / 'targets.json').read_text()):
        out.append(('casp17', t['id'], t['sequence'], '2026-04-27'))
    for t in json.loads((HERE / 'nucleo_eval' / 'targets.json').read_text())['targets']:
        out.append(('nucleo_eval', t['id'], t['sequence'], t['release']))
    return out


def cmd_library(a):
    from rnafold3d.predict import PredictConfig
    from rnafold3d.templates import load_library
    P = profiles(a)
    lib = load_library()
    t0 = time.time()
    out, n_fam = {}, 0
    # the limits the engine gives the alignments of the profiles (predict._family_alignments): used only where the
    # built-in search finds no template, and only when they cover enough of the sequence
    limits = {'below': PredictConfig().family_profiles_below, 'min_coverage': PredictConfig().family_profiles_min_coverage}
    for k, m in enumerate(lib.meta):
        if (m['release'] or '') < a.since or not a.min_len <= m['length'] <= a.max_len or m.get('dated'):
            continue
        seq = lib.chain_seq(k)
        if set(seq) - set('ACGU'):
            continue
        alns, fams = P.alignments(seq, lib, m['release'], (m['pdb'],))
        n_fam += bool(fams)
        if alns:
            out[str(k)] = alns if a.no_limits else [{**x, **limits} for x in alns]
    if a.with_infernal:                # `--family auto`: the alignments of the covariance models come last
        for k, alns in json.loads(Path(a.infernal).read_text()).items():
            out[k] = out.get(k, []) + alns
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out))
    print(f'{n_fam} queries in a family by profile, {len(out)} with an earlier chain aligned -> {a.out} ({time.time() - t0:.0f} s)')


def cmd_targets(a):
    if SUPPLEMENT.exists() and a.supplement != 'off':
        os.environ['RNAFOLD3D_TEMPLATE_SUPPLEMENT'] = str(SUPPLEMENT)
    from rnafold3d.templates import load_library, search, rank_templates
    from rnafold3d.predict import PredictConfig, given_alignments
    P = profiles(a)
    lib = load_library()
    show = lambda h: (f"{h['pdb']}_{h['chain']} identity {h['identity']:.2f} coverage {h['coverage']:.2f} pairs "
                      f"{h['pairs_compatible']}/{h['pairs_mapped']}") if h else 'none'
    changed = []
    for s, tid, seq, cutoff in all_targets():
        alns, fams = P.alignments(seq, lib, cutoff)
        if not fams:
            continue
        hits = search(seq, lib, cutoff=cutoff, max_hits=8, structure=True, refine='segments+snap')
        first = rank_templates(seq, list(hits), lib, 1) if hits else []
        new = given_alignments(seq, PredictConfig(template_cutoff=cutoff, template_alignments=tuple(alns)), lib, list(hits),
                               lambda _m: None) if alns else hits
        nf = rank_templates(seq, list(new), lib, 1) if new else []
        key = lambda h: (h['pdb'], h['chain'], len(h['aligned'])) if h else None
        ch = key(nf[0] if nf else None) != key(first[0] if first else None)
        f = fams[0]
        print(f"{s}:{tid:9s} {len(seq):4d} nt  {f['accession']} {f['family'][:18]:18s} {f['bits']:5.0f} bits, pairs "
              f"{f['pairs_formable']}/{f['pairs_mapped']}; chains {len(alns)} | before: {show(first[0] if first else None)} | "
              f"after: {show(nf[0] if nf else None)}{'   <-- changed' if ch else ''}")
        if ch:
            changed.append(f'{s}:{tid}')
        if alns and a.out:
            d = Path(a.out) / s
            d.mkdir(parents=True, exist_ok=True)
            (d / f'{tid}.json').write_text(json.dumps(alns))
    print('first template changes for:', ', '.join(changed) or 'no target')


def cmd_agree(a):
    """Families and aligned residue pairs against Infernal, on the alignments both made for the leave-one-out
    queries (rfam_bridge/library_alignments.json against the file of `library`)."""
    inf = json.loads(Path(a.infernal).read_text())
    pro = json.loads(Path(a.out).read_text())
    inf = {k: v for k, v in inf.items() if v}
    pro = {k: v for k, v in pro.items() if v}
    both = sorted(set(inf) & set(pro))
    print(f'queries with alignments: Infernal {len(inf)}, profiles {len(pro)}, both {len(both)}')
    same_fam = agree = n = 0
    shares = []
    for k in both:
        fi = inf[k][0]['source'].split()[1]
        fp = pro[k][0]['source'].split()[2]
        same_fam += fi == fp
        ti = {(x['pdb'], x['chain']): {tuple(p) for p in x['aligned']} for x in inf[k]}
        for x in pro[k]:
            ref = ti.get((x['pdb'], x['chain']))
            if ref:
                got = {tuple(p) for p in x['aligned']}
                shares.append(len(got & ref) / len(ref))
    print(f'same family: {same_fam} of {len(both)}; chains aligned by both: {len(shares)}; of the residue pairs of '
          f'Infernal, the profiles give the same in {np.mean(shares):.3f} on average (median {np.median(shares):.3f}; '
          f'below 0.5 for {sum(v < 0.5 for v in shares)})' if shares else 'no chain aligned by both')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['library', 'targets', 'agree'])
    ap.add_argument('--profiles', default='', help='profile file (default: the installed one)')
    ap.add_argument('--out', default='')
    ap.add_argument('--since', default='2021-01-01')
    ap.add_argument('--min-len', type=int, default=40)
    ap.add_argument('--max-len', type=int, default=250)
    ap.add_argument('--supplement', default='', help="targets: 'off' to leave the dated supplement out")
    ap.add_argument('--infernal', default=str(HERE / 'rfam_bridge' / 'library_alignments.json'))
    ap.add_argument('--with-infernal', action='store_true',
                    help='library: add the alignments of --infernal after those of the profiles (as --family auto)')
    ap.add_argument('--no-limits', action='store_true',
                    help='library: write the profile alignments without the limits the engine gives them')
    a = ap.parse_args()
    {'library': cmd_library, 'targets': cmd_targets, 'agree': cmd_agree}[a.command](a)


if __name__ == '__main__':
    main()
