"""Templates of remote relatives through Rfam covariance models: which benchmark targets it reaches, and the
calibration set for the rule that decides when the engine uses them (rnafold3d/family.py, 2.7.0).

Why. In CASP17 the methods that gained most on natural RNAs used the family: Nucleo reads an alignment of
homologous sequences, and the LaRNAl / R3FOLD groups, which use no neural network, aligned their 3D templates
with Infernal and reached TM-score 0.72-0.75 on the two glycine riboswitches where RCV, aligning the same kind
of template by sequence and secondary structure, has 0.56-0.64. A covariance model knows which columns of a
family are homologous even when the sequences have drifted apart (group I introns of two species share 30-40%
of their nucleotides).

  align     for every target of the three benchmarks (CASP16, CASP17, the Nucleo evaluation set): its Rfam
            families and the library chains of those families aligned to it, released before the benchmark's
            cutoff -> rfam_bridge/alignments/<target>.json and rfam_bridge/report.txt. The benchmark scripts
            can read these files (--alignments); running them with `--set family=auto` does the same inside
            the engine.
  library   the same for the queries of benchmark/template_selection.py (library chains released since a date,
            each against the chains released before it, its own entry excluded) -> library_alignments.json,
            the input of `template_selection.py run --family`

Needs Infernal and Rfam.cm with Rfam.clanin (see rnafold3d/family.py):
  python benchmark/rfam_bridge.py align --infernal ~/.rcv/benchmarks/infernal_env/bin --rfam ~/.rcv/benchmarks/rfam

Fairness: a covariance model is built from the family's seed alignment, which Rfam curates from sequences and,
for some families, from published structures. The models used here are those of Rfam 15.1, built in 2024 and
2025: before every target of CASP17 and of the Nucleo evaluation set was released, but during or after CASP16.
Library chains are date-restricted by the engine as always.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'src'))
WORK = HERE / 'rfam_bridge'


def all_targets():
    """[{'id', 'set', 'sequence', 'cutoff'}] of the three benchmarks."""
    out = []
    for t in json.loads((HERE / 'casp16' / 'targets.json').read_text()):
        out.append({'id': t['id'], 'set': 'casp16', 'sequence': t['sequence'], 'cutoff': '2024-05-01'})
    for t in json.loads((HERE / 'casp17' / 'targets.json').read_text()):
        out.append({'id': t['id'], 'set': 'casp17', 'sequence': t['sequence'], 'cutoff': '2026-04-27'})
    for t in json.loads((HERE / 'nucleo_eval' / 'targets.json').read_text())['targets']:
        out.append({'id': t['id'], 'set': 'nucleo_eval', 'sequence': t['sequence'], 'cutoff': t['release']})
    return out


def bridge(a):
    from rnafold3d.family import Bridge
    from rnafold3d.templates import load_library
    return Bridge(load_library(), infernal=a.infernal or None, rfam=a.rfam or None, cache=WORK / 'cache', cpu=a.cpu)


def cmd_align(a):
    br = bridge(a)
    (WORK / 'alignments').mkdir(parents=True, exist_ok=True)
    lines = []
    for t in all_targets():
        out, fams = br.alignments(t['sequence'], t['cutoff'])
        (WORK / 'alignments' / f"{t['id']}.json").write_text(json.dumps(out))
        fam = ', '.join(f"{f['family']} {f['accession']}" for f in fams) or 'no family'
        lines.append(f"{t['set'] + ':' + t['id']:24s} {len(t['sequence']):4d} nt  {fam:32s} " + ('; '.join(
            f"{x['pdb']}_{x['chain']} ({x['release']}) cov {x['coverage']:.0%} id {x['identity']:.0%}" for x in out[:4]) or '-'))
        print(lines[-1], flush=True)
    (WORK / 'report.txt').write_text('\n'.join(lines) + '\n')


def cmd_library(a):
    import numpy as np
    br = bridge(a)
    lib = br.lib
    ks = [k for k, m in enumerate(lib.meta) if (m['release'] or '') >= a.since and 40 <= m['length'] <= 250
          and not m.get('dated') and np.isnan(lib.chain_xyz(k)[:, 0]).mean() < 0.2
          and not set(lib.chain_seq(k)) - set('ACGU')]
    out, n_family = {}, 0
    for n, k in enumerate(ks):
        m = lib.meta[k]
        aln, fams = br.alignments(lib.chain_seq(k), m['release'], (m['pdb'],))
        n_family += bool(fams)
        if aln:
            out[k] = aln
        if n % 100 == 0:
            print(f'  {n}/{len(ks)} queries', flush=True)
    (WORK / 'library_alignments.json').write_text(json.dumps(out))
    print(f'{len(ks)} queries, {n_family} in an Rfam family, {len(out)} with a family template '
          f'-> {WORK / "library_alignments.json"}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['align', 'library'])
    ap.add_argument('--infernal', default='', help='folder of the Infernal programs (default: RNAFOLD3D_INFERNAL, PATH)')
    ap.add_argument('--rfam', default='', help='folder with Rfam.cm (pressed) and Rfam.clanin (default: RNAFOLD3D_RFAM)')
    ap.add_argument('--cpu', default='1')
    ap.add_argument('--since', default='2021-01-01', help='library: queries released on or after this date')
    a = ap.parse_args()
    {'align': cmd_align, 'library': cmd_library}[a.command](a)


if __name__ == '__main__':
    main()
