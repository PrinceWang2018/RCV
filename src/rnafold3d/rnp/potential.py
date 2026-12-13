"""The knowledge-based part of the protein-RNA score: what is seen in the PDB, counted.

For every pair (amino acid, nucleotide group) and every distance shell between their centres, the table
holds the log-odds of that pair at that distance against the same shell with the labels drawn from their
own frequencies - the usual reference state of a contact potential. A second, smaller table holds, per
amino acid, whether it is found against a **helical** or a **single-stranded** nucleotide more often than
that RNA offers: the measured form of "arginine grips the backbone, an aromatic reads an unpaired base".

The tables are built by `tools/build_rnp_potential.py` from one entry per 30%-identity protein family of
every protein-RNA complex in the PDB at 3.0 A or better, **with the docking benchmark's families left
out**, and ship as `data/rnp_contacts_v1.npz`. The numbers are log-odds in kT-like units, not energies.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

import numpy as np

WEIGHTS_FILE = Path(__file__).resolve().parents[1] / 'data' / 'rnp_contacts_v1.npz'

AMINO = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
         'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')
NUCLEOTIDES = ('A', 'C', 'G', 'U')
GROUPS = ('phosphate', 'sugar', 'base')
GROUP_ATOMS = {
    'phosphate': frozenset(('P', 'OP1', 'OP2', 'O1P', 'O2P', "O5'", "O3'")),
    'sugar': frozenset(("C1'", "C2'", "C3'", "C4'", "O4'", "O2'")),
    'base': None,                        # the ring atoms, whichever the nucleotide has
}
EDGES = np.array([0.0, 4.5, 6.0, 7.5, 9.0, 10.5, 12.0])
CUTOFF = float(EDGES[-1])


def available(path=None):
    return Path(path or WEIGHTS_FILE).exists()


@lru_cache(maxsize=4)
def load(path=None):
    """The tables as a dict, or None when the file is not there (the score then runs on physics alone)."""
    p = Path(path or WEIGHTS_FILE)
    if not p.exists():
        return None
    z = np.load(p, allow_pickle=False)
    info = json.loads(str(z['info'])) if 'info' in z else {}
    return {'potential': z['potential'].astype(np.float64), 'context': z['context'].astype(np.float64),
            'edges': z['edges'].astype(np.float64), 'info': info,
            'amino': [str(a) for a in z['amino']], 'groups': [str(g) for g in z['groups']]}


def group_index(base, group):
    """The column of the table for a nucleotide type and one of its three groups."""
    try:
        return NUCLEOTIDES.index(base) * len(GROUPS) + GROUPS.index(group)
    except ValueError:
        return -1


def pair_values(prot, target, table=None):
    """Sum of the log-odds over every (residue centre, nucleotide group) pair within the cutoff.

    Returns (total, per_residue, per_nucleotide, n_pairs). `prot` is a `Protein` placed where it is to be
    scored, `target` an `RnaTarget`.
    """
    table = table if table is not None else load()
    n_res, n_nt = prot.n_residues, target.n
    per_res = np.zeros(n_res)
    per_nt = np.zeros(n_nt)
    if table is None or not n_res or not n_nt:
        return 0.0, per_res, per_nt, 0
    pot, edges = table['potential'], table['edges']
    pts = target.res_points                                   # (n_nt, 3 groups, 3)
    ok = target.res_points_ok
    gi = np.array([[group_index(target.sequence[i] if i < len(target.sequence) else 'N', g)
                    for g in GROUPS] for i in range(n_nt)], int)
    flat_xyz, flat_col, flat_nt = [], [], []
    for i in range(n_nt):
        for g in range(len(GROUPS)):
            if ok[i, g] and gi[i, g] >= 0:
                flat_xyz.append(pts[i, g])
                flat_col.append(gi[i, g])
                flat_nt.append(i)
    if not flat_xyz:
        return 0.0, per_res, per_nt, 0
    flat_xyz = np.array(flat_xyz)
    flat_col = np.array(flat_col, int)
    flat_nt = np.array(flat_nt, int)
    d = np.linalg.norm(prot.res_centre[:, None, :] - flat_xyz[None, :, :], axis=2)
    near = (d < edges[-1]) & (prot.res_type[:, None] >= 0)
    ri, gj = np.nonzero(near)
    if not len(ri):
        return 0.0, per_res, per_nt, 0
    shells = np.digitize(d[ri, gj], edges[1:-1])
    vals = pot[prot.res_type[ri], flat_col[gj], shells]
    np.add.at(per_res, ri, vals)
    np.add.at(per_nt, flat_nt[gj], vals)
    return float(vals.sum()), per_res, per_nt, int(len(ri))


def context_values(prot, target, contacts, table=None):
    """The helix / single-strand preference term, over the residues that actually touch the RNA.

    `contacts` is a list of (residue index, nucleotide index) atom-level contacts.
    """
    table = table if table is not None else load()
    if table is None or not contacts:
        return 0.0, {}
    ctx = table['context']
    total, counted = 0.0, {}
    seen = set()
    for ri, ni in contacts:
        if (ri, ni) in seen:
            continue
        seen.add((ri, ni))
        t = prot.res_type[ri]
        if t < 0:
            continue
        c = 0 if target.stem[ni] else 1
        total += float(ctx[t, c])
        counted[('stem' if c == 0 else 'loop')] = counted.get('stem' if c == 0 else 'loop', 0) + 1
    return total, counted


def describe(table=None):
    """What the tables are, for the methods text and the window."""
    table = table if table is not None else load()
    if table is None:
        return {'available': False}
    info = dict(table['info'])
    info['available'] = True
    ctx = table['context']
    pref = sorted(((AMINO[i], round(float(ctx[i, 0]), 2), round(float(ctx[i, 1]), 2)) for i in range(len(AMINO))),
                  key=lambda r: r[2])
    info['single_stranded_preference'] = pref
    return info
