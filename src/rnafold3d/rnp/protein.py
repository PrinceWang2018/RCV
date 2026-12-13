"""The protein as the RNA-protein docking needs it: heavy atoms, types, charges and the groups that stack.

The protein is the moving partner here (the RNA ensemble is what RCV owns, so the RNA is the receptor and
the protein is placed against it). What the score needs from a protein is small and can be read from the
residue names, exactly as `screening.receptor` does for the RNA:

* **donors and acceptors** per residue type, backbone included;
* **formal charges**: Arg and Lys positive, Asp and Glu negative, the N- and C-termini left neutral because
  a domain cut out of a longer chain has no real termini; His is given a small positive charge (a quarter
  of a proton), the usual compromise for pH 7;
* **apolar carbons**, as a table rather than by perception;
* **the groups that stack on a base**: the rings of Phe, Tyr, Trp and His, and the guanidinium of Arg,
  which stacks on bases as often as an aromatic ring does;
* **metal ions** held by the protein (Zn in a zinc finger, Mg): they are kept, because they often make the
  contact to the RNA backbone - a zinc-finger protein docked without its zinc is a different molecule.

Waters, buffer molecules and nucleic acid chains in the same file are dropped. A file with several models
(NMR) gives the first unless another is asked for.
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np

from ..screening.chem import DEFAULT_RADIUS, XS_RADIUS

AMINO = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
         'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')
AMINO_INDEX = {a: i for i, a in enumerate(AMINO)}
ALIAS = {'MSE': 'MET', 'SEC': 'CYS', 'PYL': 'LYS', 'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'HIE': 'HIS',
         'HID': 'HIS', 'HIP': 'HIS', 'CSO': 'CYS', 'SEP': 'SER', 'TPO': 'THR', 'PTR': 'TYR', 'MLY': 'LYS',
         'M3L': 'LYS', 'KCX': 'LYS', 'LLP': 'LYS', 'CME': 'CYS', 'OCS': 'CYS', 'CSD': 'CYS', 'NLE': 'LEU',
         'ABA': 'ALA', 'DAL': 'ALA', 'DAR': 'ARG', 'DGL': 'GLU', 'DLY': 'LYS', 'DPR': 'PRO', 'DVA': 'VAL'}
ONE_LETTER = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
              'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
              'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
METALS = {'ZN': 2.0, 'MG': 2.0, 'MN': 2.0, 'CA': 2.0, 'FE': 2.0, 'CU': 2.0, 'NI': 2.0, 'CO': 2.0, 'K': 1.0, 'NA': 1.0}
WATER = {'HOH', 'DOD', 'WAT', 'H2O'}
NUCLEIC = {'A', 'C', 'G', 'U', 'I', 'DA', 'DC', 'DG', 'DT', 'DU', 'PSU', '5MC', '7MG', '1MA', '2MG', 'OMG',
           'OMC', 'H2U', '4SU', 'M2G', '5MU', 'YG'}

# side-chain donors, acceptors and apolar carbons per residue (the backbone is added for every residue)
SIDE = {
    'ALA': {'apolar': ('CB',)},
    'ARG': {'donor': ('NE', 'NH1', 'NH2'), 'apolar': ('CB', 'CG')},
    'ASN': {'donor': ('ND2',), 'acceptor': ('OD1',), 'apolar': ('CB',)},
    'ASP': {'acceptor': ('OD1', 'OD2'), 'apolar': ('CB',)},
    'CYS': {'donor': ('SG',), 'acceptor': ('SG',), 'apolar': ('CB',)},
    'GLN': {'donor': ('NE2',), 'acceptor': ('OE1',), 'apolar': ('CB', 'CG')},
    'GLU': {'acceptor': ('OE1', 'OE2'), 'apolar': ('CB', 'CG')},
    'GLY': {},
    'HIS': {'donor': ('ND1', 'NE2'), 'acceptor': ('ND1', 'NE2'), 'apolar': ('CB',)},
    'ILE': {'apolar': ('CB', 'CG1', 'CG2', 'CD1')},
    'LEU': {'apolar': ('CB', 'CG', 'CD1', 'CD2')},
    'LYS': {'donor': ('NZ',), 'apolar': ('CB', 'CG', 'CD')},
    'MET': {'acceptor': ('SD',), 'apolar': ('CB', 'CG', 'SD', 'CE')},
    'PHE': {'apolar': ('CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ')},
    'PRO': {'apolar': ('CB', 'CG', 'CD')},
    'SER': {'donor': ('OG',), 'acceptor': ('OG',), 'apolar': ()},
    'THR': {'donor': ('OG1',), 'acceptor': ('OG1',), 'apolar': ('CG2',)},
    'TRP': {'donor': ('NE1',), 'apolar': ('CB', 'CG', 'CD1', 'CD2', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2')},
    'TYR': {'donor': ('OH',), 'acceptor': ('OH',), 'apolar': ('CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2')},
    'VAL': {'apolar': ('CB', 'CG1', 'CG2')},
}
BACKBONE_DONOR = ('N',)
BACKBONE_ACCEPTOR = ('O', 'OXT')
# formal charges, spread over the atoms that carry them
CHARGE = {
    'ARG': {'NE': 0.2, 'CZ': 0.4, 'NH1': 0.2, 'NH2': 0.2},
    'LYS': {'NZ': 1.0},
    'ASP': {'OD1': -0.5, 'OD2': -0.5},
    'GLU': {'OE1': -0.5, 'OE2': -0.5},
    'HIS': {'ND1': 0.125, 'NE2': 0.125},                 # a quarter of a proton at pH 7
}
# small dipole charges, so that a polar contact without a formal charge is not invisible
DIPOLE = {'N': -0.35, 'O': -0.45, 'S': -0.10}
# groups whose plane can stack on a base: the ring atoms, in order
STACK_GROUPS = {
    'PHE': (('CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2'),),
    'TYR': (('CG', 'CD1', 'CE1', 'CZ', 'CE2', 'CD2'),),
    'HIS': (('CG', 'ND1', 'CE1', 'NE2', 'CD2'),),
    'TRP': (('CD2', 'CE2', 'CZ2', 'CH2', 'CZ3', 'CE3'), ('CG', 'CD1', 'NE1', 'CE2', 'CD2')),
    'ARG': (('NE', 'CZ', 'NH1', 'NH2'),),                # the guanidinium stacks like a ring
}


class Protein:
    """Heavy atoms of a protein, typed for the docking score.

    xyz          (n, 3) coordinates
    element      element symbol per atom
    radius       van der Waals radius per atom
    donor / acceptor / hydrophobic / metal     flags per atom
    charge       partial charge per atom
    residue      residue index per atom (0-based, over the residues kept)
    res_name     three-letter name per residue
    res_type     index into AMINO per residue, -1 for anything else (a metal, an unknown group)
    res_chain, res_number                       chain id and number per residue, as the file gives them
    res_centre   one point per residue: the side-chain centroid, CA for glycine - the point the
                 knowledge-based contact potential is written against
    ring_centre, ring_normal, ring_residue      the groups that can stack on a base
    """

    def __init__(self, atoms, name=''):
        self.name = name
        keys, order = {}, []
        for a in atoms:
            key = (a['chain'], a['number'], a['icode'])
            if key not in keys:
                keys[key] = len(order)
                order.append({'name': a['resname'], 'chain': a['chain'], 'number': a['number'],
                              'icode': a['icode'], 'atoms': {}})
            order[keys[key]]['atoms'][a['name']] = np.array(a['xyz'], float)
        self.residues = order
        xyz, elem, res, names = [], [], [], []
        for ri, r in enumerate(order):
            for nm, p in r['atoms'].items():
                xyz.append(p)
                elem.append(_element_of(nm, r['name']))
                res.append(ri)
                names.append(nm)
        self.xyz = np.array(xyz, float) if xyz else np.zeros((0, 3))
        self.element = elem
        self.name_of = names
        self.residue = np.array(res, int)
        self.res_name = [r['name'] for r in order]
        self.res_chain = [r['chain'] for r in order]
        self.res_number = [r['number'] for r in order]
        self.res_type = np.array([AMINO_INDEX.get(ALIAS.get(r['name'], r['name']), -1) for r in order], int)
        self._type()
        self._centres()
        self._rings()

    # ----------------------------------------------------------------------------- typing
    def _type(self):
        n = len(self.xyz)
        self.radius = np.array([XS_RADIUS.get(e, DEFAULT_RADIUS) for e in self.element])
        self.donor = np.zeros(n, bool)
        self.acceptor = np.zeros(n, bool)
        self.hydrophobic = np.zeros(n, bool)
        self.metal = np.zeros(n, bool)
        self.charge = np.zeros(n)
        for i in range(n):
            ri = self.residue[i]
            comp = ALIAS.get(self.res_name[ri], self.res_name[ri])
            nm = self.name_of[i]
            el = self.element[i]
            if comp in METALS or (el in METALS and len(self.residues[ri]['atoms']) == 1):
                self.metal[i] = True
                self.charge[i] = METALS.get(comp, METALS.get(el, 1.0))
                self.radius[i] = XS_RADIUS.get(el, 1.2)
                continue
            side = SIDE.get(comp, {})
            if nm in BACKBONE_DONOR or nm in side.get('donor', ()):
                self.donor[i] = True
            if nm in BACKBONE_ACCEPTOR or nm in side.get('acceptor', ()):
                self.acceptor[i] = True
            if nm in side.get('apolar', ()):
                self.hydrophobic[i] = True
            q = CHARGE.get(comp, {}).get(nm)
            if q is None:
                q = DIPOLE.get(el, 0.0) if nm not in ('N', 'O') else (-0.35 if nm == 'N' else -0.45)
            self.charge[i] = q
        # balance every residue except its formal charge: the carbons take what is left
        for ri in range(len(self.res_name)):
            sel = np.nonzero(self.residue == ri)[0]
            if not len(sel) or self.metal[sel].any():
                continue
            comp = ALIAS.get(self.res_name[ri], self.res_name[ri])
            formal = 1.0 if comp in ('ARG', 'LYS') else -1.0 if comp in ('ASP', 'GLU') else 0.25 if comp == 'HIS' else 0.0
            carbons = [i for i in sel if self.element[i] == 'C' and self.charge[i] == 0.0]
            excess = self.charge[sel].sum() - formal
            if carbons and abs(excess) > 1e-9:
                for i in carbons:
                    self.charge[i] -= excess / len(carbons)

    def _centres(self):
        """One point per residue for the knowledge-based potential: the side-chain centroid (CA for Gly)."""
        pts = []
        for ri, r in enumerate(self.residues):
            at = r['atoms']
            side = [v for k, v in at.items() if k not in ('N', 'CA', 'C', 'O', 'OXT')]
            if side:
                pts.append(np.mean(side, axis=0))
            elif 'CA' in at:
                pts.append(at['CA'])
            else:
                pts.append(np.mean(list(at.values()), axis=0) if at else np.zeros(3))
        self.res_centre = np.array(pts, float) if pts else np.zeros((0, 3))

    def _rings(self):
        centres, normals, owners = [], [], []
        for ri, r in enumerate(self.residues):
            comp = ALIAS.get(r['name'], r['name'])
            for group in STACK_GROUPS.get(comp, ()):
                have = [r['atoms'][a] for a in group if a in r['atoms']]
                if len(have) < 4:
                    continue
                P = np.array(have, float)
                c = P.mean(0)
                u, s, vt = np.linalg.svd(P - c)
                centres.append(c)
                normals.append(vt[2] / (np.linalg.norm(vt[2]) or 1.0))
                owners.append(ri)
        self.ring_centre = np.array(centres, float) if centres else np.zeros((0, 3))
        self.ring_normal = np.array(normals, float) if normals else np.zeros((0, 3))
        self.ring_residue = np.array(owners, int)

    # ----------------------------------------------------------------------------- geometry
    def __len__(self):
        return len(self.xyz)

    @property
    def n_residues(self):
        return len(self.res_name)

    def sequence(self):
        return ''.join(ONE_LETTER.get(ALIAS.get(r, r), 'X') for r in self.res_name)

    def centre(self):
        return self.xyz.mean(0) if len(self.xyz) else np.zeros(3)

    def radius_of_gyration(self):
        if not len(self.xyz):
            return 0.0
        d = self.xyz - self.centre()
        return float(np.sqrt((d * d).sum(axis=1).mean()))

    def moved(self, rotation=None, translation=None):
        """A copy of this protein placed by a rotation about its own centre and a translation."""
        new = object.__new__(Protein)
        new.__dict__.update(self.__dict__)
        c = self.centre()
        R = np.eye(3) if rotation is None else np.asarray(rotation, float)
        t = np.zeros(3) if translation is None else np.asarray(translation, float)
        new.xyz = (self.xyz - c) @ R.T + c + t
        new.res_centre = (self.res_centre - c) @ R.T + c + t
        if len(self.ring_centre):
            new.ring_centre = (self.ring_centre - c) @ R.T + c + t
            new.ring_normal = self.ring_normal @ R.T
        new.residues = [{**r, 'atoms': dict(r['atoms'])} for r in self.residues]
        k = 0
        for r in new.residues:
            for nm in list(r['atoms']):
                r['atoms'][nm] = new.xyz[k]
                k += 1
        return new

    def mapped(self, rotation, origin, destination):
        """A copy with every atom moved by x -> (x - origin) @ R.T + destination.

        Used when a docked complex has to be put on another copy of the same RNA (the benchmark moves a
        pose made on a predicted RNA onto the experimental one).
        """
        R = np.asarray(rotation, float)
        origin = np.asarray(origin, float)
        destination = np.asarray(destination, float)
        new = object.__new__(Protein)
        new.__dict__.update(self.__dict__)
        new.xyz = (self.xyz - origin) @ R.T + destination
        new.res_centre = (self.res_centre - origin) @ R.T + destination
        if len(self.ring_centre):
            new.ring_centre = (self.ring_centre - origin) @ R.T + destination
            new.ring_normal = self.ring_normal @ R.T
        new.residues = [{**r, 'atoms': dict(r['atoms'])} for r in self.residues]
        k = 0
        for r in new.residues:
            for nm in list(r['atoms']):
                r['atoms'][nm] = new.xyz[k]
                k += 1
        return new

    def summary(self):
        kinds = {}
        for r in self.res_name:
            kinds[r] = kinds.get(r, 0) + 1
        charged = sum(1 for t in self.res_type if t >= 0 and AMINO[t] in ('ARG', 'LYS'))
        neg = sum(1 for t in self.res_type if t >= 0 and AMINO[t] in ('ASP', 'GLU'))
        metals = sorted({self.res_name[self.residue[i]] for i in range(len(self.xyz)) if self.metal[i]})
        return {'name': self.name, 'atoms': int(len(self.xyz)), 'residues': int(self.n_residues),
                'chains': sorted(set(self.res_chain)), 'sequence': self.sequence(),
                'basic_residues': int(charged), 'acidic_residues': int(neg),
                'net_charge': round(float(self.charge.sum()), 1), 'metals': metals,
                'radius_of_gyration': round(self.radius_of_gyration(), 1)}


def _element_of(name, resname=''):
    nm = name.strip()
    if resname.strip().upper() in METALS:
        return resname.strip().upper()
    m = re.match(r'^[0-9]*([A-Za-z]{1,2})', nm)
    if not m:
        return 'C'
    sym = m.group(1).upper()
    if sym in ('CA',) and resname.strip().upper() not in METALS:
        return 'C'                                   # CA is the alpha carbon, not calcium, inside a residue
    if sym in ('ZN', 'MG', 'MN', 'FE', 'CU', 'NI', 'CO', 'SE', 'NA', 'CL', 'BR'):
        return sym
    return sym[0]


# --------------------------------------------------------------------------------------- reading
def _pdb_atoms(text, model=1):
    out = []
    current = 0
    for line in text.splitlines():
        if line.startswith('MODEL'):
            try:
                current = int(line[10:14])
            except ValueError:
                current += 1
            continue
        if line.startswith('ENDMDL'):
            if current >= model:
                break
            continue
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        alt = line[16]
        if alt not in (' ', 'A'):
            continue
        name = line[12:16].strip()
        if line[76:78].strip().upper() in ('H', 'D') or (not line[76:78].strip() and name.startswith('H')):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        out.append({'name': name, 'resname': line[17:20].strip().upper(), 'chain': line[21].strip() or 'A',
                    'number': line[22:26].strip(), 'icode': line[26].strip(), 'xyz': xyz,
                    'element': line[76:78].strip().upper()})
    return out


def _cif_atoms(text, model=None):
    """Atoms of one model of an mmCIF file (`structure_io.parse_cif` gives one list per item)."""
    from ..structure_io import parse_cif
    site = parse_cif(text).get('_atom_site')
    if not site:
        return []
    need = ('label_atom_id', 'Cartn_x', 'Cartn_y', 'Cartn_z')
    if any(c not in site for c in need):
        return []
    n = len(site['Cartn_x'])
    col = lambda k, default='': site[k] if k in site else [default] * n
    chain = col('auth_asym_id') if 'auth_asym_id' in site else col('label_asym_id')
    num = col('auth_seq_id') if 'auth_seq_id' in site else col('label_seq_id')
    comp = col('auth_comp_id') if 'auth_comp_id' in site else col('label_comp_id')
    names, xs, ys, zs = site['label_atom_id'], site['Cartn_x'], site['Cartn_y'], site['Cartn_z']
    elems, alts = col('type_symbol'), col('label_alt_id', '.')
    icodes = col('pdbx_PDB_ins_code', '')
    models = col('pdbx_PDB_model_num', '1')
    want_model, out = None, []
    for i in range(n):
        if want_model is None:
            want_model = str(model) if model is not None else models[i]
        if models[i] != want_model:
            continue
        el = (elems[i] or '').upper()
        if el in ('H', 'D'):
            continue
        if alts[i] not in ('.', '?', '', 'A'):
            continue
        try:
            xyz = (float(xs[i]), float(ys[i]), float(zs[i]))
        except ValueError:
            continue
        out.append({'name': names[i].strip().strip('"'), 'resname': comp[i].strip().upper(),
                    'chain': chain[i].strip() or 'A',
                    'number': ('' if num[i] in ('.', '?') else num[i]),
                    'icode': ('' if icodes[i] in ('.', '?') else icodes[i]), 'xyz': xyz, 'element': el})
    return out


def read_protein(path=None, text=None, chains=None, model=None, keep_metals=True, name=''):
    """Read a protein from a PDB or mmCIF file (optionally .gz).

    `chains`: only these chain ids (default: every protein chain in the file). Nucleic acid chains, waters
    and buffer molecules are dropped; metal ions within 3.5 A of the protein are kept unless `keep_metals`
    is false.
    """
    if text is None:
        p = Path(path)
        raw = p.read_bytes()
        if raw[:2] == b'\x1f\x8b':
            raw = gzip.decompress(raw)
        text = raw.decode('utf-8', 'replace')
        name = name or p.name
    looks_cif = '_atom_site.' in text[:400000] or text.lstrip().startswith('data_')
    atoms = _cif_atoms(text, model=model) if looks_cif else _pdb_atoms(text, model=model or 1)
    if not atoms:
        raise ValueError('no atoms were found in this file')
    want = None if not chains else {str(c).strip() for c in chains}
    kept, ions = [], []
    for a in atoms:
        comp = a['resname']
        if comp in WATER:
            continue
        if want is not None and a['chain'] not in want:
            continue
        if comp in METALS or (a['element'] in METALS and a['name'].strip().upper() in METALS):
            ions.append(a)
            continue
        if comp in NUCLEIC and a['name'].strip("'\"") in ("C1", "C2", "C3", "C4", "O4", 'P', 'OP1', 'OP2'):
            continue                                     # a nucleotide: not part of the protein
        if ALIAS.get(comp, comp) not in AMINO_INDEX:
            continue
        kept.append(a)
    if not kept:
        raise ValueError('this file holds no protein chain' + ('' if want is None else ' with the chosen chains'))
    if keep_metals and ions:
        P = np.array([a['xyz'] for a in kept], float)
        for a in ions:
            d = np.linalg.norm(P - np.array(a['xyz'], float), axis=1).min()
            if d < 3.5:
                kept.append(a)
    return Protein(kept, name=name)


def chains_in(path=None, text=None):
    """What a file holds: [{'chain', 'kind', 'residues', 'sequence'}] - used to let the user choose."""
    if text is None:
        raw = Path(path).read_bytes()
        if raw[:2] == b'\x1f\x8b':
            raw = gzip.decompress(raw)
        text = raw.decode('utf-8', 'replace')
    looks_cif = '_atom_site.' in text[:400000] or text.lstrip().startswith('data_')
    atoms = _cif_atoms(text) if looks_cif else _pdb_atoms(text)
    seen = {}
    for a in atoms:
        key = (a['chain'], a['number'], a['icode'])
        ch = seen.setdefault(a['chain'], {'chain': a['chain'], 'protein': [], 'rna': [], 'other': 0, 'seen': set()})
        if key in ch['seen']:
            continue
        comp = a['resname']
        if comp in WATER:
            continue
        ch['seen'].add(key)
        if ALIAS.get(comp, comp) in AMINO_INDEX:
            ch['protein'].append(ONE_LETTER.get(ALIAS.get(comp, comp), 'X'))
        elif comp in NUCLEIC:
            ch['rna'].append(comp)
        else:
            ch['other'] += 1
    out = []
    for ch in seen.values():
        kind = 'protein' if len(ch['protein']) >= max(3, len(ch['rna'])) else ('rna' if ch['rna'] else 'other')
        out.append({'chain': ch['chain'], 'kind': kind,
                    'residues': len(ch['protein']) if kind == 'protein' else len(ch['rna']),
                    'sequence': ''.join(ch['protein']) if kind == 'protein' else ''.join(
                        c if len(c) == 1 else 'N' for c in ch['rna'])})
    return [c for c in out if c['residues'] > 0]
