"""A 3D model of the query from another source as a template (2.7.0).

The source can be a deep-learning predictor (Nucleo, AlphaFold 3, ...), a homology model or an earlier run. The
model must be of the query itself: the same sequence, or the query with residues missing. It enters the search
the way a library template does (templates.hypothesis): its canonical base pairs are the secondary structure,
its C4'-C4' distances are restraints whose tolerance grows with the distance, its torsions start the chain and
its atoms guide the final Cartesian fit. Crossing pairs become base-pair restraints. Residues the model does not
have are folded by the query's own energy.

What this does and does not do. The engine rebuilds the model with its own exact bond geometry and its
validation, and the other hypotheses (library templates, the physics search) still get their share of the
trajectories, so the ensemble keeps alternative conformations. It does not make the model more accurate: a
model with the wrong fold gives a first conformation with the wrong fold.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .annotate import canonical_pairs, nested_subset, pairs_to_dotbracket, dotbracket_to_pairs
from .build import GLY
from .domains import TEMPLATE_ATOMS, torsions_of

MIN_COVERAGE = 0.5          # a model that holds less of the query than this is refused


def _map_chain(chain_seq, query):
    """{position in the chain: position in the query}: identity when the sequences are equal, otherwise the
    common blocks of four or more identical letters, in order."""
    if chain_seq == query:
        return {k: k for k in range(len(query))}
    import difflib
    out = {}
    for blk in difflib.SequenceMatcher(None, chain_seq, query, autojunk=False).get_matching_blocks():
        if blk.size >= 4:
            out.update({blk.a + k: blk.b + k for k in range(blk.size)})
    return out


def read_model(path, query):
    """{query position: {atom name: xyz}} from the RNA chain of a PDB or mmCIF file that fits the query best
    (first model of the file). Raises ValueError when no chain holds MIN_COVERAGE of the query."""
    from .structure_io import read_models
    models = read_models(path)
    if not models or not models[0][1]:
        raise ValueError(f'{Path(path).name}: no RNA chain')
    best = {}
    for ch in models[0][1].values():
        res = [r for r in ch.residues if r.base in 'ACGU' and "C4'" in r.atoms]
        m = _map_chain(''.join(r.base for r in res), query)
        if len(m) > len(best):
            best = {q: {k: np.asarray(v, float) for k, v in res[c].atoms.items()} for c, q in m.items()}
    if len(best) < MIN_COVERAGE * len(query):
        raise ValueError(f'{Path(path).name}: the model holds {len(best)} of the {len(query)} nucleotides of the '
                         f'sequence (at least {MIN_COVERAGE:.0%} are needed); is it a model of this RNA?')
    return best


def hypothesis(query, path, temperature=37.0, dmax=30.0):
    """Secondary structure, restraints, torsions and template atoms from a model file (see the module text).

    Returns the fields of templates.hypothesis plus 'label' (file name), 'covered' (fraction of the query) and
    'n_restraints'."""
    from .templates import _drop_short_hairpins
    n = len(query)
    res = read_model(path, query)
    objs = [SimpleNamespace(index=q, base=query[q], atoms=a) for q, a in sorted(res.items())]
    pairs = [(i, j) for i, j, _typ in canonical_pairs(objs) if j - i > 3]
    nested, crossing = nested_subset(pairs)
    nested = _drop_short_hairpins(nested)
    covered = set(res)
    energy = None
    try:                                   # fold the residues the model does not have, its pairs enforced
        import RNA
        md = RNA.md()
        md.temperature = temperature
        md.noLP = 0
        fc = RNA.fold_compound(query, md)
        for i, j in nested:
            fc.hc_add_bp(i + 1, j + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS | RNA.CONSTRAINT_CONTEXT_ENFORCE)
        for q in covered - {x for p in nested for x in p}:
            fc.hc_add_up(q + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
        s, e = fc.mfe()
        folded = [(i - 1, j - 1) for i, j in dotbracket_to_pairs(s)]
        if set(nested) <= set(folded):
            nested = _drop_short_hairpins(sorted(folded))
            energy = round(e, 2)
    except Exception:
        pass
    taken = {x for p in nested for x in p}
    crossing = [(i, j) for i, j in crossing if i not in taken and j not in taken]
    qi = np.array(sorted(res))
    X = np.array([res[q]["C4'"] for q in qi])
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    a, b = np.triu_indices(len(qi), 1)
    keep = (qi[b] - qi[a] >= 3) & (D[a, b] <= dmax)
    a, b = a[keep], b[keep]
    d = D[a, b]
    restraints = {'i': qi[a].tolist(), 'j': qi[b].tolist(), 'd': np.round(d, 2).tolist(),
                  'tol': np.round(0.6 + 0.04 * d, 2).tolist()}
    full = [res.get(q, {}) for q in range(n)]
    torsions = {q: row for q, row in enumerate(torsions_of(full)) if q in res}
    atoms = {}
    for q, r in res.items():
        vals = []
        for nm in TEMPLATE_ATOMS:
            v = r.get(GLY[query[q]] if nm == 'NG' else nm)
            vals.append(None if v is None else [round(float(c), 3) for c in v])
        atoms[q] = vals
    return {'dbn': pairs_to_dotbracket(n, nested, offset=0), 'pairs': nested, 'restraints': crossing,
            'energy_kcal_mol': energy, 'distance_restraints': restraints, 'torsions': torsions,
            'template_atoms': {'names': list(TEMPLATE_ATOMS), 'atoms': atoms, 'group': {q: 0 for q in res}},
            'label': Path(path).name, 'covered': len(res) / n, 'n_restraints': len(restraints['i'])}
