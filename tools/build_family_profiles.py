"""Build the family profiles of rnafold3d/profiles.py from the seed alignments of Rfam.

For every family of `Rfam.seed` (Stockholm; https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.seed.gz, CC0)
with 20 to 1,000 consensus columns:

  1. the consensus columns are those in which at least half of the seed sequences have a nucleotide;
  2. the profile is counted from the seed rows (rnafold3d.profiles.profile_from_alignment), the consensus
     structure is read from the `SS_cons` line (pseudoknots included);
  3. every chain of the template library of 20 to 600 nt is scored against all profiles and assigned to a
     family by the rule the engine applies to a query (Profiles.assign).

Only the families that have a chain in the library are written: a family without a solved member gives no
template. `--supplement` writes the chains of a dated supplement of the library (benchmarks) into a small file
beside it, for the same families.

    python tools/build_family_profiles.py --seed ~/.rcv/benchmarks/rfam/Rfam.seed.gz --workers 15 \
        [--supplement benchmark/data/pdb_rna_dated_v2.npz] [--out src/rnafold3d/data/rfam_profiles_v1.npz]

Needs ViennaRNA (the pairing probabilities of the chains). Infernal is not needed.
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
MIN_COLUMNS, MAX_COLUMNS = 20, 1000
MIN_CHAIN, MAX_CHAIN = 20, 600
RESIDUES = set('ACGUNRYKMSWBDHV')


def seed_families(path):
    """(accession, name, {row: aligned text}, SS_cons) of every alignment of a Stockholm file (.gz or plain)."""
    opener = gzip.open if str(path).endswith('.gz') else open
    acc = name = None
    rows, ss = {}, ''
    with opener(path, 'rt', encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#=GF AC'):
                acc = line.split()[2].split('.')[0]
            elif line.startswith('#=GF ID'):
                name = line.split()[2]
            elif line.startswith('#=GC SS_cons '):
                ss += line.split()[2]
            elif line.startswith('//'):
                if acc and rows:
                    yield acc, name, rows, ss
                acc = name = None
                rows, ss = {}, ''
            elif line.strip() and not line.startswith('#'):
                parts = line.split()
                if len(parts) == 2:
                    rows[parts[0]] = rows.get(parts[0], '') + parts[1]


def family_arrays(rows, ss):
    """The profile and the structure of one seed alignment, or None when it cannot be used."""
    from rnafold3d.family import structure_columns
    from rnafold3d.profiles import profile_from_alignment
    width = {len(r) for r in rows.values()}
    if len(width) != 1 or len(ss) != next(iter(width)):
        return None
    A = np.array([list(r.upper().replace('T', 'U')) for r in rows.values()])
    res = np.isin(A, list(RESIDUES))
    cols = np.where(res.mean(axis=0) >= 0.5)[0]
    C = len(cols)
    if not MIN_COLUMNS <= C <= MAX_COLUMNS:
        return None
    seen = np.searchsorted(cols, np.arange(A.shape[1]), side='right')      # consensus columns up to each column
    other = np.ones(A.shape[1], bool)
    other[cols] = False
    ins = np.zeros((A.shape[0], C + 1), int)
    for k in np.unique(seen[other]):
        ins[:, k] = res[:, other & (seen == k)].sum(axis=1)
    P = profile_from_alignment(A[:, cols], ins)
    pos = {int(c): k for k, c in enumerate(cols)}
    nested, crossing = structure_columns(ss)
    P['pairs'] = [(pos[a], pos[b]) for a, b in nested if a in pos and b in pos]
    P['crossing'] = [(pos[a], pos[b]) for a, b in crossing if a in pos and b in pos]
    state = np.full(C, 2, np.int8)
    for a, b in P['pairs'] + P['crossing']:
        state[a], state[b] = 0, 1
    P['state'] = state
    P['n_seed'] = int(A.shape[0])
    return P


def pack(fams, source, extra=None):
    """The arrays of a data file for [(accession, name, P)]."""
    meta = {'source': source, 'created': datetime.date.today().isoformat(),
            'families': [{'accession': a, 'name': n, 'columns': int(len(P['Dc'])), 'seed_sequences': P['n_seed'],
                          'pairs': len(P['pairs']), 'pseudoknot_pairs': len(P['crossing'])} for a, n, P in fams]}
    meta.update(extra or {})
    cat = lambda key, dt: np.concatenate([np.asarray(P[key], dt) for _a, _n, P in fams]) if fams else np.zeros(0, dt)
    pairs = [(f, i, j) for f, (_a, _n, P) in enumerate(fams) for i, j in P['pairs'] + P['crossing']]
    return {'meta': np.array(json.dumps(meta)), 'S': cat('S', np.float16), 'Dc': cat('Dc', np.float16),
            'Io': cat('Io', np.float16), 'Ie': cat('Ie', np.float16), 'state': cat('state', np.int8),
            'pairs': np.array(pairs, np.int32).reshape(-1, 3)}


_SET = None
_KNOWN = {}


def _assign(job):
    """One chain against all profiles (worker): (chain id, result or None, its best scores)."""
    cid, seq = job
    if cid in _KNOWN:                             # scores of an earlier run: the scan, the slow part, is skipped
        bits = np.zeros(len(_SET.length), np.float32)
        for f, b in _KNOWN[cid]:
            bits[f] = b
    else:
        bits = _SET.scan(seq)
    top = [(int(f), round(float(bits[f]), 2)) for f in np.argsort(-bits)[:8]]
    a = _SET.assign(seq, bits=bits)
    if a is None:
        return cid, None, top
    cols = sorted(a['map'])
    return cid, (a['family'], round(a['bits'], 1), cols, [a['map'][c] for c in cols]), top


def assign_chains(profiles, chains, workers, scores=None):
    """{chain id: (family index, bits, columns, residues)} for [(chain id, sequence)]. `scores`: a file that keeps
    the eight best scan scores of every chain; when it exists they are read instead of scanning again (the
    family indices are those of the seed file, so the file belongs to one Rfam release)."""
    global _SET, _KNOWN
    _SET = profiles
    _KNOWN = json.loads(Path(scores).read_text()) if scores and Path(scores).exists() else {}
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(workers) as pool:
            got = pool.map(_assign, chains, chunksize=8)
    else:
        got = [_assign(c) for c in chains]
    if scores:
        _KNOWN.update({cid: top for cid, _r, top in got})
        Path(scores).write_text(json.dumps(_KNOWN))
    return {cid: r for cid, r, _top in got if r is not None}


def library_chains(lib, first=0):
    out = []
    for k in range(first, lib.n_chains):
        seq = lib.chain_seq(k)
        if MIN_CHAIN <= len(seq) <= MAX_CHAIN and not set(seq) - set('ACGU'):
            m = lib.meta[k]
            out.append((f"{m['pdb']}_{m['chain']}", seq))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--seed', required=True, help='Rfam.seed or Rfam.seed.gz')
    ap.add_argument('--release', default='Rfam 15.1', help='name of the Rfam release, for the record')
    ap.add_argument('--library', default='', help='template library (default: the installed one)')
    ap.add_argument('--supplement', default='', help='dated supplement of the library: its chains go to <file>.profiles.json')
    ap.add_argument('--out', default=str(ROOT / 'src' / 'rnafold3d' / 'data' / 'rfam_profiles_v1.npz'))
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--limit', type=int, default=0, help='only every n-th chain of the library (a quick test)')
    ap.add_argument('--scores', default='', help='file that keeps the scan scores of the chains (written; read when it '
                                                 'exists, so a build with another acceptance rule need not scan again)')
    a = ap.parse_args()
    from rnafold3d.profiles import Profiles, sequence_checksum
    from rnafold3d.templates import Library, LIBRARY_FILE
    t0 = time.time()
    fams = []
    for acc, name, rows, ss in seed_families(a.seed):
        P = family_arrays(rows, ss)
        if P is not None:
            fams.append((acc, name, P))
    print(f'{len(fams)} families with {MIN_COLUMNS}-{MAX_COLUMNS} consensus columns ({time.time() - t0:.0f} s)', flush=True)
    every = Profiles(arrays=pack(fams, a.release))
    lib = Library(Path(a.library) if a.library else LIBRARY_FILE)
    chains = library_chains(lib)
    if a.limit:
        chains = chains[::a.limit]
    got = assign_chains(every, chains, a.workers, a.scores)
    used = sorted({r[0] for r in got.values()})
    print(f'{len(got)} of {len(chains)} library chains ({MIN_CHAIN}-{MAX_CHAIN} nt) in {len(used)} families '
          f'({time.time() - t0:.0f} s)', flush=True)
    new = {f: k for k, f in enumerate(used)}
    ids = sorted(got)
    extra = {'release': a.release, 'library': lib.version, 'chains': ids,
             'rule': 'rnafold3d.profiles.Profiles.assign'}
    arrays = pack([fams[f] for f in used], f'{a.release} seed alignments (CC0)', extra)
    arrays['chain_family'] = np.array([new[got[c][0]] for c in ids], np.int16)
    arrays['chain_off'] = np.concatenate([[0], np.cumsum([len(got[c][2]) for c in ids])]).astype(np.int32)
    arrays['chain_cols'] = np.concatenate([got[c][2] for c in ids]).astype(np.int16) if ids else np.zeros(0, np.int16)
    arrays['chain_res'] = np.concatenate([got[c][3] for c in ids]).astype(np.int16) if ids else np.zeros(0, np.int16)
    seq_of = dict(chains)
    arrays['chain_crc'] = np.array([sequence_checksum(seq_of[c]) for c in ids], np.int64)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out, **arrays)
    print(f'wrote {a.out} ({Path(a.out).stat().st_size / 1e6:.2f} MB): {len(used)} families, {len(ids)} chains', flush=True)
    by = {}
    for c in ids:
        by[got[c][0]] = by.get(got[c][0], 0) + 1
    top = sorted(by.items(), key=lambda kv: -kv[1])[:15]
    print('   largest: ' + ', '.join(f'{fams[f][1]} {n}' for f, n in top))
    if a.supplement:
        sup = Library(Path(a.supplement))
        kept = Profiles(arrays=arrays)
        sup_chains = library_chains(sup)
        got2 = assign_chains(kept, sup_chains, a.workers)
        sup_seq = dict(sup_chains)
        side = Path(a.supplement).with_suffix('.profiles.json')
        side.write_text(json.dumps({'profiles': Path(a.out).name, 'created': datetime.date.today().isoformat(),
                                    'chains': {c: [kept.accession[r[0]], r[2], r[3], sequence_checksum(sup_seq[c])]
                                               for c, r in sorted(got2.items())}}))
        print(f'wrote {side}: {len(got2)} chains of the supplement', flush=True)


if __name__ == '__main__':
    main()
