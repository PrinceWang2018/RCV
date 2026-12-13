"""The score of one protein-RNA complex, and the numbers a docking paper reports about an interface.

Two halves:

**The score.** Physical terms over heavy atoms, in the form the compound docking of `screening.score`
already uses (so the two share their shape and their units), plus the knowledge-based contact potential
of `potential.py`:

    gauss1, gauss2   contact: two Gaussians of the surface distance, one tight, one loose
    repulsion        overlap, the square of the surface distance where it is negative - **weighted down
                     for loop and single-stranded nucleotides**, because those can move out of the way
                     and a helix cannot (the soft-core way of admitting flexibility in a rigid search)
    hbond            donor against acceptor at contact, in both directions
    salt_bridge      a positive side-chain nitrogen against a phosphate oxygen: the interaction that
                     holds most protein-RNA complexes together, counted explicitly rather than left to
                     the Coulomb term
    hydrophobic      apolar atom against apolar atom
    stacking         an aromatic side chain (or an arginine guanidinium) against the face of a base
    electrostatic    Coulomb with a distance-dependent dielectric, explicit phosphate charges
    desolvation      the cost of burying a charge
    metal            an RNA phosphate oxygen at coordinating distance of a protein-held Zn/Mg
    contacts         the knowledge-based log-odds (potential.py), the only fitted part

**The descriptors.** What a reader expects to see about an interface, whatever score produced it:
buried surface area, the number of atom contacts, hydrogen bonds and salt bridges, the nucleotides and
residues at the interface, and all of these split into the **stem** part and the **loop / single-stranded**
part. A conformation-selective result is a statement about those two numbers, so they are first-class.

The weights are set, not fitted: each is chosen so that one good interaction of its kind weighs about as
much as one hydrogen bond. Only the contact potential is counted from data, and it is counted from
complexes whose protein families are not in the benchmark.
"""
from __future__ import annotations

import numpy as np

from . import potential as KB

CUTOFF = 8.0
EPS_MIN = 3.0
COULOMB = 332.0

WEIGHTS = {
    'gauss1': -0.0356, 'gauss2': -0.00516, 'repulsion': 0.840,     # the shape terms, as in the compound score
    'hbond': -0.587, 'salt_bridge': -0.900, 'hydrophobic': -0.0351,
    'stacking': -0.250, 'electrostatic': 0.050, 'desolvation': 0.110, 'metal': -0.700,
    'contacts': 0.120,                   # the knowledge-based term, scaled to the size of a hydrogen bond
    'context': 0.250,                    # the helix / single-strand preference of each contacting residue
}
LOOP_REPULSION = 0.35                    # how much of the overlap penalty a flexible nucleotide pays
TERMS = ('gauss1', 'gauss2', 'repulsion', 'hbond', 'salt_bridge', 'hydrophobic', 'stacking',
         'electrostatic', 'desolvation', 'metal', 'contacts', 'context')

CONTACT_DISTANCE = 4.0                   # A, heavy atom to heavy atom: an interface contact
HBOND_DISTANCE = 3.5
SALT_DISTANCE = 4.0
BASIC_N = {'NZ', 'NE', 'NH1', 'NH2', 'ND1', 'NE2'}
PHOSPHATE_O = {'OP1', 'OP2', 'O1P', 'O2P', "O5'", "O3'"}


def _slope(x, lo, hi):
    return np.clip((hi - x) / (hi - lo), 0.0, 1.0)


def _pairs_within(a, b, cutoff):
    from scipy.spatial import cKDTree
    if not len(a) or not len(b):
        return np.zeros(0, int), np.zeros(0, int)
    lists = cKDTree(a).query_ball_tree(cKDTree(b), cutoff)
    if not any(lists):
        return np.zeros(0, int), np.zeros(0, int)
    i = np.concatenate([np.full(len(p), k, int) for k, p in enumerate(lists) if p])
    j = np.concatenate([np.asarray(p, int) for p in lists if p])
    return i, j


def pair_terms(prot, target, soft_loops=True):
    """The physical terms of one placed complex, as raw values before the weights."""
    rec = target.receptor
    out = {t: 0.0 for t in TERMS}
    i, j = _pairs_within(prot.xyz, rec.xyz, CUTOFF)
    if not len(i):
        return out, (i, j)
    r = np.linalg.norm(prot.xyz[i] - rec.xyz[j], axis=1)
    d = r - prot.radius[i] - rec.radius[j]
    w = _slope(r, CUTOFF - 2.0, CUTOFF)
    out['gauss1'] = float(np.sum(np.exp(-(d / 0.5) ** 2) * w))
    out['gauss2'] = float(np.sum(np.exp(-((d - 3.0) / 2.0) ** 2) * w))
    over = np.where(d < 0, d * d, 0.0)
    if soft_loops:
        flex = ~target.atom_stem[j]
        over = np.where(flex, over * LOOP_REPULSION, over)
    out['repulsion'] = float(np.sum(over))
    phob = prot.hydrophobic[i] & rec.hydrophobic[j]
    out['hydrophobic'] = float(np.sum(_slope(d[phob], 0.5, 1.5)))
    hb = (prot.donor[i] & rec.acceptor[j]).astype(float) + (prot.acceptor[i] & rec.donor[j]).astype(float)
    out['hbond'] = float(np.sum(_slope(d, -0.7, 0.0) * hb))
    basic = np.array([prot.name_of[k] in BASIC_N and prot.charge[k] > 0.05 for k in i], bool)
    phos = np.array([str(rec.name[k]).strip() in PHOSPHATE_O and rec.charge[k] < -0.3 for k in j], bool)
    out['salt_bridge'] = float(np.sum(_slope(r[basic & phos], SALT_DISTANCE - 0.5, SALT_DISTANCE + 0.5)))
    q = prot.charge[i] * rec.charge[j]
    out['electrostatic'] = float(np.sum(COULOMB * q / (4.0 * np.maximum(r, EPS_MIN) ** 2) * w))
    vol = 4 / 3 * np.pi * rec.radius[j] ** 3
    out['desolvation'] = float(np.sum(np.abs(prot.charge[i]) * vol * np.exp(-(r / 3.5) ** 2) / 100.0))
    if prot.metal.any():
        met = prot.metal[i] & np.array([str(rec.name[k]).strip() in PHOSPHATE_O for k in j], bool)
        if met.any():
            out['metal'] = float(np.sum(np.exp(-((r[met] - 2.1) / 0.5) ** 2) * w[met]))
    out['stacking'] = stacking(prot, target)
    return out, (i, j)


def stacking(prot, target):
    """Aromatic side chains and arginine guanidinium groups against the face of a base."""
    rec = target.receptor
    if not len(prot.ring_centre) or not len(rec.ring_centre):
        return 0.0
    total = 0.0
    d = np.linalg.norm(prot.ring_centre[:, None, :] - rec.ring_centre[None, :, :], axis=2)
    near = np.nonzero(d < 6.5)
    for a, b in zip(*near):
        v = rec.ring_centre[b] - prot.ring_centre[a]
        dist = np.linalg.norm(v)
        if dist < 1e-6:
            continue
        na, nb = prot.ring_normal[a], rec.ring_normal[b]
        parallel = abs(float(na @ nb))                       # 1 when the planes are parallel
        offset = abs(float((v / dist) @ na))                 # 1 when one ring sits above the other
        total += float(np.exp(-((dist - 3.8) / 1.2) ** 2) * parallel * offset)
    return total


def contacts_of(prot, target, pairs=None, distance=CONTACT_DISTANCE):
    """Atom contacts of the interface: (residue index, nucleotide index) pairs and the atom pairs."""
    rec = target.receptor
    i, j = _pairs_within(prot.xyz, rec.xyz, distance) if pairs is None else pairs
    if pairs is not None:
        r = np.linalg.norm(prot.xyz[i] - rec.xyz[j], axis=1)
        keep = r <= distance
        i, j = i[keep], j[keep]
    res = prot.residue[i]
    nt = np.asarray(rec.residue, int)[j]
    seen = sorted(set(zip(res.tolist(), nt.tolist())))
    return seen, (i, j)


def sasa(xyz, radii, probe=1.4, points=92, subset=None):
    """Solvent-accessible surface area per atom (Shrake-Rupley). `subset`: only these atoms are measured."""
    from scipy.spatial import cKDTree
    xyz = np.asarray(xyz, float)
    radii = np.asarray(radii, float) + probe
    n = len(xyz)
    if n == 0:
        return np.zeros(0)
    k = np.arange(points) + 0.5                                  # a Fibonacci sphere: even, deterministic
    phi = np.arccos(1 - 2 * k / points)
    theta = np.pi * (1 + 5 ** 0.5) * k
    unit = np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)
    tree = cKDTree(xyz)
    out = np.zeros(n)
    idx = range(n) if subset is None else np.asarray(subset, int)
    for a in idx:
        near = [b for b in tree.query_ball_point(xyz[a], radii[a] + radii.max()) if b != a]
        if not near:
            out[a] = 4 * np.pi * radii[a] ** 2
            continue
        test = xyz[a] + unit * radii[a]
        d = np.linalg.norm(test[:, None, :] - xyz[near][None, :, :], axis=2)
        free = np.all(d >= radii[near][None, :], axis=1)
        out[a] = 4 * np.pi * radii[a] ** 2 * free.mean()
    return out


def buried_area(prot, target, pairs=None):
    """Buried surface area of the complex (A^2), total and the RNA side split into stem and loop."""
    rec = target.receptor
    i, j = _pairs_within(prot.xyz, rec.xyz, 8.0) if pairs is None else pairs
    if not len(i):
        return {'total': 0.0, 'protein': 0.0, 'rna': 0.0, 'rna_stem': 0.0, 'rna_loop': 0.0}
    pi = np.unique(i)
    rj = np.unique(j)
    both = np.vstack([prot.xyz, rec.xyz])
    radii = np.concatenate([prot.radius, rec.radius])
    free_p = sasa(prot.xyz, prot.radius, subset=pi)
    free_r = sasa(rec.xyz, rec.radius, subset=rj)
    bound = sasa(both, radii, subset=np.concatenate([pi, len(prot.xyz) + rj]))
    dp = np.maximum(free_p[pi] - bound[pi], 0.0)
    dr = np.maximum(free_r[rj] - bound[len(prot.xyz) + rj], 0.0)
    stem = target.atom_stem[rj]
    return {'total': float(dp.sum() + dr.sum()), 'protein': float(dp.sum()), 'rna': float(dr.sum()),
            'rna_stem': float(dr[stem].sum()), 'rna_loop': float(dr[~stem].sum())}


def score(prot, target, weights=None, soft_loops=True, table=None, descriptors=True):
    """Score one placed complex and describe its interface.

    Returns a dict with `score` (lower is better), the raw terms, the knowledge-based parts, and - unless
    `descriptors` is off - the buried area, the contacts and the stem/loop split.
    """
    w = dict(WEIGHTS, **(weights or {}))
    raw, pairs = pair_terms(prot, target, soft_loops=soft_loops)
    table = table if table is not None else KB.load()
    kb_total, kb_res, kb_nt, kb_pairs = KB.pair_values(prot, target, table=table)
    raw['contacts'] = kb_total
    res_nt, close = contacts_of(prot, target, pairs=pairs)
    ctx_total, ctx_counts = KB.context_values(prot, target, res_nt, table=table)
    raw['context'] = ctx_total
    total = sum(w[t] * raw[t] for t in TERMS)
    out = {'score': float(total), 'terms': {t: float(raw[t]) for t in TERMS},
           'weighted': {t: float(w[t] * raw[t]) for t in TERMS},
           'knowledge_pairs': kb_pairs, 'per_nucleotide': kb_nt.tolist()}
    if not descriptors:
        return out
    rec = target.receptor
    ci, cj = close
    nt_of = np.asarray(rec.residue, int)
    contact_nt = sorted({int(nt_of[k]) for k in cj})
    contact_res = sorted({int(prot.residue[k]) for k in ci})
    stem_nt = [k for k in contact_nt if target.stem[k]]
    loop_nt = [k for k in contact_nt if not target.stem[k]]
    r = np.linalg.norm(prot.xyz[ci] - rec.xyz[cj], axis=1) if len(ci) else np.zeros(0)
    hb = 0
    salt = 0
    if len(ci):
        hbm = ((prot.donor[ci] & rec.acceptor[cj]) | (prot.acceptor[ci] & rec.donor[cj])) & (r <= HBOND_DISTANCE)
        hb = int(hbm.sum())
        basic = np.array([prot.name_of[k] in BASIC_N and prot.charge[k] > 0.05 for k in ci], bool)
        phos = np.array([str(rec.name[k]).strip() in PHOSPHATE_O for k in cj], bool)
        salt = int((basic & phos & (r <= SALT_DISTANCE)).sum())
    area = buried_area(prot, target, pairs=pairs)
    per_nt_contacts = {}
    for k in cj:
        n = int(nt_of[k])
        per_nt_contacts[n] = per_nt_contacts.get(n, 0) + 1
    out.update({
        'buried_area': {k: round(v, 1) for k, v in area.items()},
        'contacts': int(len(ci)),
        'contact_pairs': len(res_nt),
        'hydrogen_bonds': hb,
        'salt_bridges': salt,
        'interface_nucleotides': contact_nt,
        'interface_residues': contact_res,
        'stem_nucleotides': stem_nt,
        'loop_nucleotides': loop_nt,
        'single_stranded_share': round(len(loop_nt) / max(len(contact_nt), 1), 3),
        'stem_contacts': int(sum(1 for a, b in res_nt if target.stem[b])),
        'loop_contacts': int(sum(1 for a, b in res_nt if not target.stem[b])),
        'contacts_per_nucleotide': per_nt_contacts,
        'context_counts': ctx_counts,
    })
    return out


def split_score(prot, target, weights=None, table=None):
    """The score of the stem part and of the loop part of the interface, computed on their own.

    The RNA is cut into its helical and its flexible nucleotides and each half is scored against the whole
    protein. The two do not add up to the score of the complex (the shape terms are not additive across a
    cut), which is why they are reported next to it rather than instead of it.
    """
    out = {}
    for name, mask in (('stem', target.atom_stem), ('loop', ~target.atom_stem)):
        idx = np.nonzero(mask)[0]
        if not len(idx):
            out[name] = None
            continue
        sub = _subset_target(target, idx)
        out[name] = score(prot, sub, weights=weights, table=table, descriptors=False)['score']
    return out


def _subset_target(target, atom_idx):
    """An RnaTarget of some of its atoms, keeping the stem flags (used by `split_score`).

    The knowledge-based term reads `res_points`, one set of points per nucleotide, so those have to be
    masked too: without that the "stem score" would still count every contact with a loop nucleotide.
    """
    from .rnaside import RnaTarget
    rec = target.receptor.subset(atom_idx)
    new = object.__new__(RnaTarget)
    new.__dict__.update(target.__dict__)
    new.receptor = rec
    res = np.asarray(rec.residue, int)
    new.atom_stem = target.stem[np.clip(res, 0, target.n - 1)] if target.n else np.zeros(len(res), bool)
    kept = np.zeros(target.n, bool)
    kept[np.unique(np.clip(res, 0, target.n - 1))] = True
    new.res_points_ok = target.res_points_ok & kept[:, None]
    return new
