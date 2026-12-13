"""Derive the knowledge-based protein-RNA contact potential of `rnafold3d.rnp` from the PDB.

What it builds, in four steps that can be run separately:

    select    ask RCSB which entries hold a protein and an RNA chain at 3.0 A or better, keep one entry
              per 30%-identity protein sequence cluster (and drop everything in a cluster that the
              docking benchmark uses), write the list
    download  fetch those entries as mmCIF into the cache
    count     count the contacts: protein residue (20 types, side-chain centroid) against the three
              groups of a nucleotide (phosphate, sugar, base centre), in distance shells, and the
              single-stranded / helical context of every contacted nucleotide
    fit       turn the counts into a log-odds potential and write src/rnafold3d/data/rnp_contacts_v1.npz

    PYTHONPATH=src python tools/build_rnp_potential.py select --out benchmark/rnp/selection.json
    PYTHONPATH=src python tools/build_rnp_potential.py download --selection benchmark/rnp/selection.json
    PYTHONPATH=src python tools/build_rnp_potential.py count --selection benchmark/rnp/selection.json \
        --out benchmark/rnp/counts.npz
    PYTHONPATH=src python tools/build_rnp_potential.py fit --counts benchmark/rnp/counts.npz \
        --out src/rnafold3d/data/rnp_contacts_v1.npz

The reference state is the usual one for a contact potential: the same number of contacts in the same
distance shell, with the residue and group labels drawn from their own frequencies in this set. A score is
therefore a log-odds of "this pair at this distance" against "any pair at this distance", in kT-like units,
and it is not an energy.

**The benchmark complexes, and anything in their sequence clusters, are excluded here** (`--exclude`), so
the potential never sees the proteins it is later measured on.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

SEARCH = 'https://search.rcsb.org/rcsbsearch/v2/query'
GRAPHQL = 'https://data.rcsb.org/graphql'
FILE_URL = 'https://files.rcsb.org/download/{pdb}.cif.gz'
CACHE = ROOT / 'benchmark' / 'rnp' / 'cache'
USER_AGENT = 'rnafold3d-rnp-potential/1.0'

# the amino acids, in the order the tables use
AMINO = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
         'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')
AMINO_INDEX = {a: i for i, a in enumerate(AMINO)}
# modified or alternative names that stand for one of the twenty
AMINO_ALIAS = {'MSE': 'MET', 'SEC': 'CYS', 'PYL': 'LYS', 'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS',
               'CSO': 'CYS', 'SEP': 'SER', 'TPO': 'THR', 'PTR': 'TYR', 'MLY': 'LYS', 'M3L': 'LYS',
               'KCX': 'LYS', 'LLP': 'LYS', 'CME': 'CYS', 'OCS': 'CYS', 'CSD': 'CYS', 'NLE': 'LEU'}
NUCLEOTIDES = ('A', 'C', 'G', 'U')
GROUPS = ('phosphate', 'sugar', 'base')
# the RNA groups: which atoms make each point
GROUP_ATOMS = {
    'phosphate': ('P', 'OP1', 'OP2', 'O1P', 'O2P', "O5'", "O3'"),
    'sugar': ("C1'", "C2'", "C3'", "C4'", "O4'", "O2'"),
}
PURINE_RING = ('N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4')
PYRIMIDINE_RING = ('N1', 'C2', 'N3', 'C4', 'C5', 'C6')
# distance shells between the protein side-chain centroid and the RNA group centre
EDGES = np.array([0.0, 4.5, 6.0, 7.5, 9.0, 10.5, 12.0])
CONTACT_CUTOFF = 5.0        # A, heavy atom to heavy atom: what counts as "this residue touches this nucleotide"


# --------------------------------------------------------------------------------------- web
def _get(url, tries=4, binary=False):
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': USER_AGENT})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read() if binary else r.read().decode('utf-8')
        except (urllib.error.URLError, TimeoutError, OSError) as e:      # the PDB times out often enough
            last = e
            time.sleep(2 + 3 * k)
    raise RuntimeError(f'{url}: {last}')


def _post(url, payload, tries=4):
    data = json.dumps(payload).encode('utf-8')
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data,
                                         headers={'Content-Type': 'application/json', 'User-Agent': USER_AGENT})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.loads(r.read().decode('utf-8'))
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last = e
            time.sleep(2 + 3 * k)
    raise RuntimeError(f'{url}: {last}')


def search_entries(resolution=3.0, max_instances=12, rows=10000):
    """Entry ids with at least one protein and one RNA chain, at the given resolution or better."""
    q = {'query': {'type': 'group', 'logical_operator': 'and', 'nodes': [
        {'type': 'terminal', 'service': 'text', 'parameters': {
            'attribute': 'rcsb_entry_info.polymer_entity_count_protein', 'operator': 'greater_or_equal', 'value': 1}},
        {'type': 'terminal', 'service': 'text', 'parameters': {
            'attribute': 'rcsb_entry_info.polymer_entity_count_RNA', 'operator': 'greater_or_equal', 'value': 1}},
        {'type': 'terminal', 'service': 'text', 'parameters': {
            'attribute': 'rcsb_entry_info.resolution_combined', 'operator': 'less_or_equal', 'value': resolution}},
        {'type': 'terminal', 'service': 'text', 'parameters': {
            'attribute': 'rcsb_entry_info.deposited_polymer_entity_instance_count',
            'operator': 'less_or_equal', 'value': max_instances}},
    ]}, 'return_type': 'entry',
        'request_options': {'paginate': {'start': 0, 'rows': rows}, 'results_content_type': ['experimental']}}
    res = _post(SEARCH, q)
    return [r['identifier'] for r in res.get('result_set', [])]


ENTITY_QUERY = '''query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    rcsb_entry_info { resolution_combined experimental_method }
    polymer_entities {
      entity_poly { type rcsb_sample_sequence_length }
      rcsb_polymer_entity_group_membership { group_id aggregation_method similarity_cutoff }
      rcsb_polymer_entity_container_identifiers { auth_asym_ids }
    }
  }
}'''


def entity_info(ids, chunk=50, log=print):
    """Chain composition, resolution and the 30% sequence cluster of every protein entity."""
    out = {}
    for k in range(0, len(ids), chunk):
        part = ids[k:k + chunk]
        res = _post(GRAPHQL, {'query': ENTITY_QUERY, 'variables': {'ids': part}})
        for e in (res.get('data') or {}).get('entries') or []:
            info = e.get('rcsb_entry_info') or {}
            rec = {'title': ((e.get('struct') or {}).get('title') or '')[:200],
                   'resolution': ((info.get('resolution_combined') or [None])[0]),
                   'method': (info.get('experimental_method') or ''),
                   'protein': [], 'rna': [], 'clusters': []}
            for p in e.get('polymer_entities') or []:
                poly = p.get('entity_poly') or {}
                kind = (poly.get('type') or '').lower()
                chains = ((p.get('rcsb_polymer_entity_container_identifiers') or {}).get('auth_asym_ids') or [])
                length = poly.get('rcsb_sample_sequence_length') or 0
                if 'polypeptide' in kind:
                    rec['protein'].append({'chains': chains, 'length': length})
                    for c in p.get('rcsb_polymer_entity_group_membership') or []:
                        if c.get('aggregation_method') == 'sequence_identity' and \
                                abs(float(c.get('similarity_cutoff') or 0) - 30.0) < 1e-6:
                            rec['clusters'].append(str(c.get('group_id')))
                        elif c.get('aggregation_method') == 'matching_uniprot_accession':
                            rec['clusters'].append('uniprot:' + str(c.get('group_id')))
                elif 'ribonucleotide' in kind and 'deoxy' not in kind:
                    rec['rna'].append({'chains': chains, 'length': length})
            out[e['rcsb_id'].upper()] = rec
        log(f'  entity info {min(k + chunk, len(ids))}/{len(ids)}')
    return out


# --------------------------------------------------------------------------------------- selection
def select(args, log=print):
    ids = search_entries(resolution=args.resolution, max_instances=args.max_instances)
    log(f'{len(ids)} entries with a protein and an RNA chain at {args.resolution} A or better')
    info = entity_info(ids, log=log)
    exclude_ids = {s.strip().upper() for s in (args.exclude or '').split(',') if s.strip()}
    # everything in the sequence cluster of an excluded entry goes too; the excluded entries are asked for
    # separately, since most of them are NMR structures and so never appear in the search above
    banned = set()
    if exclude_ids:
        ex_info = entity_info(sorted(exclude_ids), log=lambda *_: None)
        for pid in exclude_ids:
            cl = (info.get(pid, {}).get('clusters') or []) + (ex_info.get(pid, {}).get('clusters') or [])
            banned.update(cl)
        log(f'{len(exclude_ids)} entries excluded, with the {len(banned)} sequence clusters they belong to')
    candidates = []
    for pid, rec in sorted(info.items()):
        if pid in exclude_ids or not rec['protein'] or not rec['rna']:
            continue
        if any(c in banned for c in rec['clusters']):
            continue
        rna_len = max((r['length'] or 0) for r in rec['rna'])
        if rna_len < args.min_rna or rna_len > args.max_rna:
            continue
        if sum((p['length'] or 0) for p in rec['protein']) < args.min_protein:
            continue
        if sum(len(r['chains']) for r in rec['rna']) > args.max_rna_chains:
            continue
        candidates.append(pid)
    # one entry per protein family: entries that share any 30%-identity cluster are the same family
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for pid in candidates:
        find(('entry', pid))
        for c in info[pid]['clusters']:
            union(('entry', pid), ('cluster', c))
    best_of = {}
    for pid in candidates:
        key = find(('entry', pid))
        cur = best_of.get(key)
        if cur is None or (info[pid]['resolution'] or 9) < (info[cur]['resolution'] or 9):
            best_of[key] = pid
    kept = sorted(best_of.values(), key=lambda p: (info[p]['resolution'] or 9))
    if args.limit:
        kept = kept[:args.limit]                       # the best-resolved of the families
    kept = sorted(kept)
    out = {'created': time.strftime('%Y-%m-%d'), 'resolution_max': args.resolution, 'families': len(best_of),
           'excluded_entries': sorted(exclude_ids), 'excluded_clusters': sorted(banned),
           'min_rna_length': args.min_rna, 'n_searched': len(ids),
           'entries': {pid: info[pid] for pid in kept}}
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=1))
    log(f'{len(kept)} entries kept (one per 30% protein sequence cluster) -> {args.out}')


def download(args, log=print):
    sel = json.loads(Path(args.selection).read_text())
    CACHE.mkdir(parents=True, exist_ok=True)
    ids = sorted(sel['entries'])
    done = 0
    for k, pid in enumerate(ids):
        path = CACHE / f'{pid}.cif.gz'
        if path.exists() and path.stat().st_size > 1000:
            done += 1
            continue
        try:
            data = _get(FILE_URL.format(pdb=pid), binary=True)
        except RuntimeError as e:
            log(f'  {pid}: {e}')
            continue
        path.write_bytes(data)
        done += 1
        if (k + 1) % 25 == 0:
            log(f'  {k + 1}/{len(ids)} ({done} in the cache)')
    log(f'{done}/{len(ids)} entries in {CACHE}')


# --------------------------------------------------------------------------------------- counting
def _read_cif_atoms(path):
    """Heavy atoms of the first model: list of (chain, resnum, resname, atom, x, y, z)."""
    from rnafold3d.rnp.protein import _cif_atoms
    text = gzip.decompress(path.read_bytes()).decode('utf-8', 'replace')
    return [(a['chain'], a['number'], a['resname'], a['name'], *a['xyz']) for a in _cif_atoms(text)]


def _residues(atoms):
    """Group atoms by (chain, residue number): {key: (resname, {atom: xyz})}."""
    out = {}
    for ch, num, comp, name, x, y, z in atoms:
        key = (ch, num)
        rec = out.get(key)
        if rec is None:
            rec = out[key] = (comp, {})
        rec[1][name] = np.array((x, y, z), float)
    return out


def _protein_points(residues):
    """One point per amino acid: the side-chain centroid (CA for glycine). Returns (types, xyz, keys, all-atoms)."""
    types, pts, keys, atoms = [], [], [], []
    for key, (comp, at) in residues.items():
        name = AMINO_ALIAS.get(comp, comp)
        if name not in AMINO_INDEX or 'CA' not in at:
            continue
        side = [v for k, v in at.items() if k not in ('N', 'CA', 'C', 'O', 'OXT')]
        centre = np.mean(side, axis=0) if side else at['CA']
        types.append(AMINO_INDEX[name])
        pts.append(centre)
        keys.append(key)
        atoms.append(np.array(list(at.values()), float))
    return np.array(types, int), (np.array(pts, float) if pts else np.zeros((0, 3))), keys, atoms


def _rna_points(residues, parents):
    """Three points per nucleotide (phosphate, sugar, base centre) with its type, plus the residue atoms."""
    recs = []
    for key, (comp, at) in residues.items():
        base = parents.get(comp)
        if base is None or base not in NUCLEOTIDES:
            continue
        ring = PURINE_RING if base in ('A', 'G') else PYRIMIDINE_RING
        pts = {}
        for g, names in GROUP_ATOMS.items():
            have = [at[n] for n in names if n in at]
            if have:
                pts[g] = np.mean(have, axis=0)
        have = [at[n] for n in ring if n in at]
        if have:
            pts['base'] = np.mean(have, axis=0)
        if not pts:
            continue
        recs.append({'key': key, 'base': base, 'points': pts,
                     'atoms': np.array(list(at.values()), float)})
    return recs


def _pairs_of_chain(recs):
    """Canonical pairs of one RNA chain from its atoms: which nucleotides are in a helix (stem) and which are not."""
    from rnafold3d.annotate import canonical_pairs
    from rnafold3d.structure_io import Residue
    residues, seq = [], []
    for k, r in enumerate(recs):
        at = r['all_atoms']
        residues.append(Residue(k + 1, r['base'], r['base'], at))
        seq.append(r['base'])
    try:
        pairs = canonical_pairs(residues)
    except Exception as e:                               # an unusual chain is not worth a crash
        print(f'    pairs failed: {e}')
        return set()
    stem = set()
    for i, j, *_ in pairs:                      # canonical_pairs numbers residues from 1
        stem.add(i - 1)
        stem.add(j - 1)
    return stem


def count(args, log=print):
    from rnafold3d.screening.receptor import PARENT
    sel = json.loads(Path(args.selection).read_text())
    ids = sorted(sel['entries'])
    nA, nG, nB = len(AMINO), len(NUCLEOTIDES) * len(GROUPS), len(EDGES) - 1
    counts = np.zeros((nA, nG, nB))
    ctx = np.zeros((nA, 2))                 # contacts of each amino acid with helical / single-stranded nucleotides
    ctx_available = np.zeros(2)             # how many nucleotides of each context the set holds
    used, skipped = [], []
    for k, pid in enumerate(ids):
        path = CACHE / f'{pid}.cif.gz'
        if not path.exists():
            skipped.append(pid)
            continue
        try:
            atoms = _read_cif_atoms(path)
        except Exception as e:                                   # a broken or unusual file is not worth a crash
            skipped.append(pid)
            log(f'  {pid}: {e}')
            continue
        by_chain = defaultdict(list)
        for a in atoms:
            by_chain[a[0]].append(a)
        prot_chains = {c for e in sel['entries'][pid]['protein'] for c in e['chains']}
        rna_chains = {c for e in sel['entries'][pid]['rna'] for c in e['chains']}
        # the protein side of this entry
        ptypes, ppts, pkeys, patoms = [], [], [], []
        for ch in prot_chains:
            if ch not in by_chain:
                continue
            t, p, kk, aa = _protein_points(_residues(by_chain[ch]))
            if len(t):
                ptypes.append(t)
                ppts.append(p)
                pkeys += [(ch, *x) for x in kk]
                patoms += aa
        if not ptypes:
            skipped.append(pid)
            continue
        ptypes = np.concatenate(ptypes)
        ppts = np.concatenate(ppts)
        # the RNA side, chain by chain (pairing is annotated per chain)
        rrecs = []
        for ch in sorted(rna_chains):
            if ch not in by_chain:
                continue
            res = _residues(by_chain[ch])
            ordered = sorted(res.items(), key=lambda kv: (int(kv[0][1]) if str(kv[0][1]).lstrip('-').isdigit() else 0))
            recs = _rna_points(dict(ordered), PARENT)
            if len(recs) < 3:
                continue
            for r in recs:
                r['all_atoms'] = {n: v for n, v in res[r['key']][1].items()}
            stem = _pairs_of_chain(recs)
            for i, r in enumerate(recs):
                r['stem'] = i in stem
            rrecs += recs
        if not rrecs:
            skipped.append(pid)
            continue
        for r in rrecs:
            ctx_available[0 if r['stem'] else 1] += 1
        # the pair counts: side-chain centroid against each RNA group centre
        gpts, gtypes, gres = [], [], []
        for ri, r in enumerate(rrecs):
            for gi, g in enumerate(GROUPS):
                if g in r['points']:
                    gpts.append(r['points'][g])
                    gtypes.append(NUCLEOTIDES.index(r['base']) * len(GROUPS) + gi)
                    gres.append(ri)
        gpts = np.array(gpts, float)
        gtypes = np.array(gtypes, int)
        gres = np.array(gres, int)
        d = np.linalg.norm(ppts[:, None, :] - gpts[None, :, :], axis=2)
        near = d < EDGES[-1]
        pi, gi = np.nonzero(near)
        shells = np.digitize(d[pi, gi], EDGES[1:-1])
        np.add.at(counts, (ptypes[pi], gtypes[gi], shells), 1.0)
        # the context term: which residues touch a helical and which a single-stranded nucleotide (atom contact)
        close = d < CONTACT_CUTOFF + 6.0                        # a cheap pre-filter on the centroid distance
        for a, b in zip(*np.nonzero(close)):
            r = rrecs[gres[b]]
            pa = patoms[a]
            if pa.size == 0:
                continue
            dd = np.linalg.norm(pa[:, None, :] - r['atoms'][None, :, :], axis=2).min()
            if dd <= CONTACT_CUTOFF:
                ctx[ptypes[a], 0 if r['stem'] else 1] += 1
        used.append(pid)
        if (k + 1) % 25 == 0:
            log(f'  {k + 1}/{len(ids)} entries, {int(counts.sum())} pair counts')
    np.savez_compressed(args.out, counts=counts, context=ctx, context_available=ctx_available,
                        edges=EDGES, amino=np.array(AMINO), groups=np.array([f'{n}:{g}' for n in NUCLEOTIDES for g in GROUPS]),
                        meta=json.dumps({'entries_used': used, 'entries_skipped': skipped,
                                         'selection': str(args.selection), 'cutoff': CONTACT_CUTOFF}))
    log(f'{len(used)} entries counted, {int(counts.sum())} pairs -> {args.out}')


# --------------------------------------------------------------------------------------- fitting
def fit(args, log=print):
    z = np.load(args.counts, allow_pickle=False)
    counts, ctx, ctx_av = z['counts'], z['context'], z['context_available']
    meta = json.loads(str(z['meta'])) if 'meta' in z else {}
    nA, nG, nB = counts.shape
    pot = np.zeros_like(counts)
    # reference: the same shell, with the residue and group labels drawn from their own frequencies
    per_shell = counts.sum(axis=(0, 1))
    pa = counts.sum(axis=(1, 2))
    pg = counts.sum(axis=(0, 2))
    pa = pa / max(pa.sum(), 1)
    pg = pg / max(pg.sum(), 1)
    prior = args.prior
    for b in range(nB):
        exp = per_shell[b] * np.outer(pa, pg)
        obs = counts[:, :, b]
        pot[:, :, b] = -np.log((obs + prior) / (exp + prior))
    pot = np.clip(pot, -args.cap, args.cap)
    # the context term: log-odds of touching a single-stranded rather than a helical nucleotide
    share = ctx / np.maximum(ctx.sum(axis=1, keepdims=True), 1)
    avail = ctx_av / max(ctx_av.sum(), 1)
    context = -np.log((share + 1e-3) / (avail[None, :] + 1e-3))
    # every residue type is found at loops more often than the RNA of this set offers them, because an
    # interface sits at a loop: that shared offset says nothing about which residue prefers what, and it
    # would otherwise pull every pose towards a loop. Only the differences between residues are kept.
    raw_context = context.copy()
    context = context - context.mean(axis=0, keepdims=True)
    context = np.clip(context, -args.cap, args.cap)
    info = {'version': 1, 'built': time.strftime('%Y-%m-%d'), 'entries': len(meta.get('entries_used') or []),
            'pairs': int(counts.sum()), 'contacts': int(ctx.sum()), 'prior': prior, 'cap': args.cap,
            'reference': 'same shell, labels from their own frequencies in this set',
            'context_available': ctx_av.tolist(), 'excluded': meta.get('selection')}
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, potential=pot.astype(np.float32), context=context.astype(np.float32),
                        context_raw=raw_context.astype(np.float32),
                        edges=EDGES, amino=np.array(AMINO),
                        groups=np.array([f'{n}:{g}' for n in NUCLEOTIDES for g in GROUPS]),
                        info=json.dumps(info))
    log(json.dumps(info, indent=1))
    order = np.argsort(context[:, 1])
    log('\nsingle-stranded preference (negative = this residue prefers unpaired RNA):')
    for i in order:
        log(f'  {AMINO[i]}  helix {context[i, 0]:+.2f}  single-stranded {context[i, 1]:+.2f}  '
            f'contacts {int(ctx[i].sum())}')
    log(f'\n-> {args.out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('select')
    s.add_argument('--out', default=str(ROOT / 'benchmark' / 'rnp' / 'selection.json'))
    s.add_argument('--resolution', type=float, default=3.0)
    s.add_argument('--max-instances', type=int, default=12, dest='max_instances')
    s.add_argument('--max-rna-chains', type=int, default=4, dest='max_rna_chains')
    s.add_argument('--min-rna', type=int, default=8)
    s.add_argument('--max-rna', type=int, default=120)
    s.add_argument('--limit', type=int, default=400)
    s.add_argument('--min-protein', type=int, default=40)
    s.add_argument('--exclude', default='')
    s.set_defaults(func=select)
    s = sub.add_parser('download')
    s.add_argument('--selection', default=str(ROOT / 'benchmark' / 'rnp' / 'selection.json'))
    s.set_defaults(func=download)
    s = sub.add_parser('count')
    s.add_argument('--selection', default=str(ROOT / 'benchmark' / 'rnp' / 'selection.json'))
    s.add_argument('--out', default=str(ROOT / 'benchmark' / 'rnp' / 'counts.npz'))
    s.set_defaults(func=count)
    s = sub.add_parser('fit')
    s.add_argument('--counts', default=str(ROOT / 'benchmark' / 'rnp' / 'counts.npz'))
    s.add_argument('--out', default=str(ROOT / 'src' / 'rnafold3d' / 'data' / 'rnp_contacts_v1.npz'))
    s.add_argument('--prior', type=float, default=5.0)
    s.add_argument('--cap', type=float, default=2.0)
    s.set_defaults(func=fit)
    a = ap.parse_args()
    a.func(a)


if __name__ == '__main__':
    main()
