"""The RNA as the docking needs it, and the one thing RCV knows that a docking program does not:
**which part of this RNA is a helix and which part is not.**

A stem is a stack of Watson-Crick pairs. It is the rigid part of an RNA: its shape is nearly the same in
every conformation of an ensemble, it is the part a prediction gets right, and a protein that touches it
mostly touches the backbone and the grooves. A loop, a bulge, a junction and a free end are the other
thing entirely: they move, they are what a prediction gets wrong, and they are where a sequence-specific
RNA-binding protein reads the bases. The two are treated differently everywhere in this package:

* the search lets a protein press into a loop (a soft core) and not into a stem (a hard core), because a
  loop can move out of the way and a helix cannot;
* the score counts stem contacts and loop contacts apart, and the knowledge-based potential carries a
  measured preference of every amino acid for helical or single-stranded RNA;
* the refinement re-samples loop residues in torsion space with the stems held fixed;
* the report says how much of the interface is helix and how much is not.

`RnaTarget` carries all of that next to the typed atoms of `screening.receptor.Receptor`, which the
small-molecule docking already uses, so both share one description of an RNA.
"""
from __future__ import annotations

import numpy as np

from ..screening.receptor import Receptor

# what a nucleotide can be; the first is the rigid class, the rest are the flexible ones
ELEMENTS = ('stem', 'hairpin', 'internal', 'bulge', 'multi', 'exterior')
FLEXIBLE = ELEMENTS[1:]


def classify(n, pairs):
    """The structure element of every nucleotide, from the nested pairs of one conformation.

    `pairs` is a sequence of (i, j) or (i, j, ...) with 0-based indices. Pseudoknotted (crossing) pairs are
    kept as stem: a crossing helix is as rigid as any other.
    """
    partner = np.full(n, -1, int)
    for p in pairs:
        i, j = int(p[0]), int(p[1])
        if 0 <= i < n and 0 <= j < n and partner[i] < 0 and partner[j] < 0:
            partner[i] = j
            partner[j] = i
    out = ['exterior'] * n
    for i in range(n):
        if partner[i] >= 0:
            out[i] = 'stem'
    for p in range(n):
        q = partner[p]
        if q <= p:
            continue
        # the loop closed by the pair (p, q): count the branches inside it
        k, branches, unpaired = p + 1, 0, []
        left, right, seen_branch = [], [], False
        while k < q:
            if partner[k] > k:
                branches += 1
                seen_branch = True
                k = partner[k] + 1
                continue
            unpaired.append(k)
            (right if seen_branch else left).append(k)
            k += 1
        if not unpaired:
            continue
        if branches == 0:
            kind = 'hairpin'
        elif branches == 1:
            kind = 'bulge' if (not left or not right) else 'internal'
        else:
            kind = 'multi'
        for k in unpaired:
            out[k] = kind
    return out, partner


def segments_of(elements):
    """The runs of consecutive flexible nucleotides: [{'kind', 'start', 'end', 'residues'}] (0-based, end inclusive)."""
    out = []
    k = 0
    n = len(elements)
    while k < n:
        if elements[k] == 'stem':
            k += 1
            continue
        j = k
        while j + 1 < n and elements[j + 1] == elements[k]:
            j += 1
        out.append({'kind': elements[k], 'start': k, 'end': j, 'residues': list(range(k, j + 1))})
        k = j + 1
    return out


class RnaTarget:
    """One conformation of an RNA: typed atoms, the pairs, and the stem/loop split.

    receptor     screening.receptor.Receptor - typed atoms, charges, base planes
    sequence     the sequence
    elements     per nucleotide: 'stem', 'hairpin', 'internal', 'bulge', 'multi' or 'exterior'
    stem         per nucleotide: True in a helix
    partner      per nucleotide: the index it pairs with, or -1
    atom_stem    per atom: True when its nucleotide is in a helix
    res_centre   per nucleotide: the three points the contact potential uses (phosphate, sugar, base)
    """

    def __init__(self, receptor, sequence, pairs, label='', numbers=None, conformation=None):
        self.receptor = receptor
        self.sequence = str(sequence)
        self.label = label
        self.conformation = conformation
        n = len(self.sequence)
        self.n = n
        self.pairs = [(int(p[0]), int(p[1])) for p in pairs]
        self.elements, self.partner = classify(n, self.pairs)
        self.stem = np.array([e == 'stem' for e in self.elements], bool)
        self.segments = segments_of(self.elements)
        self.numbers = list(numbers) if numbers is not None else list(range(1, n + 1))
        res = np.asarray(receptor.residue, int)
        self.atom_stem = self.stem[np.clip(res, 0, n - 1)] if n else np.zeros(len(res), bool)
        self._points()

    # ------------------------------------------------------------------------------- geometry
    def _points(self):
        """Phosphate, sugar and base points of every nucleotide (the knowledge-based potential's view)."""
        from .potential import GROUP_ATOMS, GROUPS
        rec = self.receptor
        res = np.asarray(rec.residue, int)
        pts = np.full((self.n, len(GROUPS), 3), np.nan)
        names = [str(a).strip() for a in rec.name]
        for g, group in enumerate(GROUPS):
            want = GROUP_ATOMS.get(group)
            if want is None:                                  # the base: whatever ring atoms the residue has
                sel = np.array([nm in _RING_ATOMS for nm in names], bool)
            else:
                sel = np.array([nm in want for nm in names], bool)
            if not sel.any():
                continue
            idx = np.nonzero(sel)[0]
            sums = np.zeros((self.n, 3))
            counts = np.zeros(self.n)
            np.add.at(sums, res[idx], rec.xyz[idx])
            np.add.at(counts, res[idx], 1.0)
            ok = counts > 0
            pts[ok, g] = sums[ok] / counts[ok, None]
        self.res_points = pts
        ok = ~np.isnan(pts[:, :, 0])
        self.res_points_ok = ok

    def with_coordinates(self, xyz):
        """The same RNA with its atoms moved (the loop refinement moves loop residues and rescores)."""
        new = object.__new__(RnaTarget)
        new.__dict__.update(self.__dict__)
        new.receptor = self.receptor.with_coordinates(xyz)
        new._points()
        return new

    @property
    def xyz(self):
        return self.receptor.xyz

    def centre(self):
        return self.receptor.xyz.mean(0) if len(self.receptor.xyz) else np.zeros(3)

    def extent(self):
        x = self.receptor.xyz
        return float(np.linalg.norm(x.max(0) - x.min(0))) if len(x) else 0.0

    def composition(self):
        c = {e: int(sum(1 for x in self.elements if x == e)) for e in ELEMENTS}
        c['flexible'] = int(self.n - c['stem'])
        return c

    # ------------------------------------------------------------------------------- sources
    @classmethod
    def from_document(cls, doc, coords, k=0, pairs=None):
        """One conformation of an RCV document. `pairs` default: the annotated pairs of that conformation."""
        rec = Receptor.from_document(doc, coords, k)
        if pairs is None:
            pairs = _doc_pairs(doc, k)
        numbers = [r.get('num') for r in doc.get('residues') or []] or None
        return cls(rec, doc['sequence'], pairs, label=doc.get('name') or '', numbers=numbers, conformation=k)

    @classmethod
    def from_structure(cls, path=None, text=None, chain=None, model=None, label='', pairs=None):
        """An RNA chain of a PDB or mmCIF file; the pairs are annotated from the coordinates.

        `chain` picks one chain of a file that holds several (a complex, a crystal with copies); without
        it the longest RNA chain is taken.
        """
        from pathlib import Path

        from ..annotate import canonical_pairs
        from ..structure_io import Residue
        from .protein import _cif_atoms, _pdb_atoms
        if text is None:
            raw = Path(path).read_bytes()
            if raw[:2] == b'\x1f\x8b':
                import gzip
                raw = gzip.decompress(raw)
            text = raw.decode('utf-8', 'replace')
            label = label or Path(path).name
        looks_cif = '_atom_site.' in text[:400000] or text.lstrip().startswith('data_')
        atoms = _cif_atoms(text, model=model) if looks_cif else _pdb_atoms(text, model=model or 1)
        by_chain = {}
        for a in atoms:
            base = PARENT_BASE.get(a['resname'])
            if base is None:
                continue
            by_chain.setdefault(a['chain'], []).append((a, base))
        if chain is not None:
            picked = by_chain.get(str(chain))
            if not picked:
                raise ValueError(f'this file holds no RNA in chain {chain}')
        elif by_chain:
            picked = max(by_chain.values(), key=lambda v: len({(x[0]['number'], x[0]['icode']) for x in v}))
        else:
            raise ValueError('this file holds no RNA chain')
        residues, order = [], {}
        for a, base in picked:
            key = (a['number'], a['icode'])
            if key not in order:
                order[key] = {'base': base, 'comp': a['resname'], 'atoms': {}, 'number': a['number']}
                residues.append(order[key])
            order[key]['atoms'][a['name']] = np.array(a['xyz'], float)
        res_objs = [Residue(i + 1, r['base'], r['comp'], r['atoms']) for i, r in enumerate(residues)]
        if pairs is None:
            pairs = [(p[0] - 1, p[1] - 1) for p in canonical_pairs(res_objs)]
        xyz, el, res_idx, name, resname = [], [], [], [], []
        for i, r in enumerate(residues):
            for nm, p in r['atoms'].items():
                xyz.append(p)
                el.append(_element_of(nm))
                res_idx.append(i)
                name.append(nm)
                resname.append(r['comp'])
        rec = Receptor(np.array(xyz, float), el, res_idx, name, resname)
        seq = ''.join(r['base'] for r in residues)
        numbers = []
        for r in residues:
            try:
                numbers.append(int(r['number']))
            except (TypeError, ValueError):
                numbers.append(len(numbers) + 1)
        return cls(rec, seq, pairs, label=label, numbers=numbers)


_RING_ATOMS = {'N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4'}
# which residue names are a nucleotide, and of which base (the engine's own table)
from ..screening.receptor import PARENT as PARENT_BASE   # noqa: E402


def _element_of(name):
    nm = str(name).strip().strip('"\'')
    for ch in nm:
        if ch.isalpha():
            return ch.upper()
    return 'C'


def _looks_like_path(v):
    from pathlib import Path
    if isinstance(v, Path):
        return True
    return isinstance(v, str) and '\n' not in v and len(v) < 4096


def _doc_pairs(doc, k):
    """The pairs of conformation k of a document (0-based), from its stored dot-bracket or pair list."""
    conf = doc['conformations'][k]
    pairs = conf.get('pairs')
    if pairs:
        return [(int(p[0]), int(p[1])) for p in pairs]
    dbn = conf.get('dbn') or conf.get('structure') or ''
    if dbn:
        from ..annotate import dotbracket_to_pairs
        return [(p[0] - 1, p[1] - 1) for p in dotbracket_to_pairs(dbn)]
    return []
