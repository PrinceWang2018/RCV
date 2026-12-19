"""Position-matched RNA comparisons and the three layers of an RCV project report.

Positions in reports are one-based sequence positions. Only the API's model indices are zero-based.
"""
from __future__ import annotations

import math
import numpy as np

from rnafold3d.annotate import HBONDS
from . import __version__, probing, rcvfile
from .data import _helices, _kabsch, _rmsd_fit


def _indices(doc, name):
    return {r: a for a, (r, atom) in enumerate(zip(doc['atoms']['residue'], doc['atoms']['names']))
            if atom == name}


def _tm(mobile, target, length):
    """Fixed correspondence C3' score. RNA d0 from US-align param_set.h, parameter_set4final_C3prime.
    Iteratively refine the fit, retaining the best score. No sequence realignment or fragment search.
    """
    if len(target) < 3:
        return None
    d0 = next((v for n, v in ((11, .3), (15, .4), (19, .5), (23, .6), (29, .7))
               if length <= n), .6 * math.sqrt(length - .5) - 2.5)
    from .insight import _kabsch as weighted_fit
    weights = np.ones(len(target))
    best = 0.
    for _ in range(20):
        rot, shift = weighted_fit(mobile, target, weights)
        terms = 1 / (1 + np.sum((mobile @ rot + shift - target)**2, axis=1) / d0**2)
        score = float(terms.sum()) / length
        if score <= best + 1e-8:
            break
        best, weights = score, terms**2
    return round(best, 4)


def _pairs(conf):
    return {(i + 1, j + 1) for i, j, *_ in conf['pairs']}


def _features(pairs):
    stems = [h for h in _helices(pairs) if len(h) >= 2]
    loops = [(i + 1, j - 1) for i, j in pairs if j > i + 1 and
             not any(i < x < j or i < y < j for x, y in pairs)]
    return {'stems': stems, 'hairpin_loops': sorted(loops)}


def _hydrogen_contacts(doc, xyz, conf):
    # Same base atoms and distance cutoff as the engine's canonical/wobble annotation.
    seq = doc['sequence']
    atoms = [{} for _ in seq]
    for i, (r, name) in enumerate(zip(doc['atoms']['residue'], doc['atoms']['names'])):
        atoms[r][name] = xyz[i]
    contacts = []
    for i, j, *_ in conf['pairs']:
        if (seq[i], seq[j]) not in HBONDS:
            i, j = j, i
        for a, b in HBONDS.get((seq[i], seq[j]), ()):
            if a in atoms[i] and b in atoms[j]:
                d = float(np.linalg.norm(atoms[i][a] - atoms[j][b]))
                if d <= 3.5:
                    contacts.append([i + 1, a, j + 1, b, round(d, 2)])
    return contacts


def _thermo(doc):
    """Unconstrained baseline, independent of the fit to experimental data."""
    seq = doc['sequence']
    if len(seq) > 400 or set(seq) - set('ACGU') or any(not m['code'] for m in doc.get('modifications', [])):
        return {'unavailable': 'Requires a supported RNA of up to 400 nt.'}
    try:
        import RNA
        from rnafold3d import modifications
        mods = modifications.normalize([{'pos': m['index'] + 1, 'code': m['code']}
                                        for m in doc.get('modifications', [])], seq)
        fc, used = modifications.fold_compound(seq, mods)
        dbn, mfe = fc.mfe()
        fc.exp_params_rescale(mfe)
        _, energy = fc.pf()
        if not all(math.isfinite(v) and abs(v) < 1e4 for v in (mfe, energy)):
            raise ValueError('Energy outside the supported range')
        return {'vienna': RNA.__version__, 'temperature_C': 37, 'mfe_dbn': dbn, 'mfe_kcal_mol': round(mfe, 3),
                'ensemble_kcal_mol': round(energy, 3), 'modifications': used}
    except (ImportError, ValueError, RuntimeError, AttributeError) as exc:
        return {'unavailable': str(exc)}


def _experimental(doc, parts):
    columns = {}
    profile = parts.get('probing') or {}
    if profile.get('values') and len(profile['values']) == len(doc['sequence']):
        kind = profile.get('kind', 'SHAPE')
        columns[kind + '_AUC'] = probing.agreement(doc, profile['values'], kind)
    fit = (parts.get('expdata') or {}).get('fit') or {}
    for dataset in fit.get('datasets', []):
        vals = dataset.get('agreement')
        if vals and len(vals) == len(doc['conformations']):
            columns[dataset['kind'] + ('_cc' if dataset['kind'] == 'map' else '_chi2')] = vals
    return columns


def _coverage(doc, other, atom):
    i, j = _indices(doc, atom), _indices(other, atom)
    pos = sorted(i.keys() & j.keys())
    return pos, [i[p] for p in pos], [j[p] for p in pos]


def _geometry(x, y, pos, region, stems, length, traces):
    """Fit y to x once globally. A separate fit within a region measures change of shape."""
    result = {'matched_c4': len(pos), 'global_rmsd_A': None, 'local_rmsd_A': None}
    if len(pos) < 3:
        return result
    rot, shift = _kabsch(y, x)
    aligned = y @ rot + shift
    delta = aligned - x
    d = np.linalg.norm(delta, axis=1)
    index = {p + 1: i for i, p in enumerate(pos)}
    displacement = [None] * length
    for p, i in index.items():
        displacement[p - 1] = round(float(d[i]), 3)
    result.update(global_rmsd_A=round(float(np.sqrt(np.mean(d*d))), 3), displacement_A=displacement,
                  largest_moves=sorted((p for p in index if displacement[p - 1] > 0), key=lambda p: -d[index[p]])[:5])

    # Contiguous runs with displacement above 3 Å, in contrast to the shape after a separate local fit.
    shifted = []
    for p, i in index.items():
        if d[i] > 3.0:
            if shifted and shifted[-1][1] == p - 1:
                shifted[-1][1] = p
            else:
                shifted.append([p, p])
    result['shifted_regions'] = shifted

    def measure(sites):
        idx = [index[p] for p in sites if p in index]
        return {'matched': len(idx),
                'local_rmsd_A': round(_rmsd_fit(x[idx], y[idx]), 3) if len(idx) >= 3 else None,
                'centroid_shift_A': round(float(np.linalg.norm(delta[idx].mean(0))), 3) if idx else None}
    result.update(measure(region))
    result['local_rmsd_5nt_A'] = [measure(range(max(1, p - 2), min(length, p + 2) + 1))['local_rmsd_A']
                                   if p in index else None for p in range(1, length + 1)]
    result['reference_stems'] = [{'outer_pair': h[0], 'inner_pair': h[-1],
                                  **measure([p for pair in h for p in pair])} for h in stems]
    if traces:
        result['trace'] = np.round(aligned, 4).tolist()
    return result


def report(doc, reference=0, region=(), other=None, parts=None, other_parts=None, traces=False):
    """Compare each model in other (default doc) with one reference from doc."""
    from .server import confidence_of
    other = doc if other is None else other
    n = len(doc['sequence'])
    if n != len(other['sequence']):
        raise ValueError('Use equally long RNAs. Positions are matched in sequence order.')
    if type(reference) is not int or not 0 <= reference < len(doc['conformations']):
        raise ValueError('Choose a reference conformation in this ensemble.')
    region = list(region)
    if any(type(p) is not int or not 1 <= p <= n for p in region):
        raise ValueError(f'Choose positions between 1 and {n}.')
    region = sorted(set(region))
    ref = doc['conformations'][reference]
    pairs = _pairs(ref)
    features = _features(pairs)
    pos, a, b = _coverage(doc, other, "C4'")
    _, ca, cb = _coverage(doc, other, "C3'")
    X = rcvfile.doc_coords(doc).astype(float)
    Y = X if doc is other else rcvfile.doc_coords(other).astype(float)
    x = X[reference, a]
    result = {
        'version': __version__, 'reference': {'name': doc['name'], 'sequence': doc['sequence'],
            'modifications': doc.get('modifications', []), 'model': reference + 1, 'label': ref['label'],
            'pairs': sorted(pairs), 'dbn': ref['dbn'], **features},
        'name': other['name'], 'sequence': other['sequence'], 'modifications': other.get('modifications', []),
        'region': region, 'baseline_2d': _thermo(other), 'models': [],
        'methods': [
            'One-based sequence positions. C4′ Kabsch fit globally and independently within the selected region.',
            'Displacements and centroid shifts use the global fit. Local fits require at least three matched atoms.',
            'Local profiles fit each position with up to two neighbors on each side. Shifted runs move over 3 Å.',
            'Stem changes compare exact stacked runs. A shortened stem replaces its previous run. Hairpin ranges exclude the closing pair.',
            'Edited sites use the global displacement and the moving local fit centred at that position.',
            'C3′ TM-score estimate with RNA length scaling and fixed correspondence, normalized by reference length.',
            'Pair F1 measures canonical and wobble agreement with the chosen reference. No pairs on either side gives null.',
            'Clashes are heavy-atom overlaps per 1000 atoms. H-bond candidates use canonical and wobble atom distances up to 3.5 Å.',
            'MFE and ensemble energy are unconstrained sequence baselines at 37 °C. Model ΔG uses nested 2D pairs.',
            'Confidence is on a 0–100 scale. Empty experimental consistency means no matching data were loaded.']}
    if traces:
        result['positions'] = [p + 1 for p in pos]
        result['reference']['trace'] = x.round(4).tolist()
    if doc is not other:
        # Only the selected reference needs scoring, including when A is a large ensemble.
        single = dict(doc, conformations=[ref])
        columns = _experimental(doc, parts or {})
        selected = report(single, region=region)
        quality = selected['models'][0]
        quality['model'] = reference + 1
        if columns:
            quality['experimental_consistency'] = {name: vals[reference] for name, vals in columns.items()}
        result['reference'].update(baseline_2d=selected['baseline_2d'], quality=quality)

        def labels(d):
            names = list(d['sequence'])
            for m in d.get('modifications', []):
                names[m['index']] += '[' + (m['code'] or m['comp']) + ']'
            return names
        result['variants'] = [{'pos': k, 'from': u, 'to': v}
                              for k, (u, v) in enumerate(zip(labels(doc), labels(other)), 1) if u != v]
    try:
        confidence = confidence_of(other)
    except (OSError, ValueError, RuntimeError, KeyError, IndexError) as exc:
        confidence = None
        result['confidence_unavailable'] = str(exc)
    columns = _experimental(other, (parts if other is doc else other_parts) or {})
    for k, conf in enumerate(other['conformations']):
        values = conf['values']
        validation = conf.get('validation') or {}
        current = _pairs(conf)
        contacts = _hydrogen_contacts(other, Y[k], conf)
        size = len(pairs) + len(current)
        q = _geometry(x, Y[k, b], pos, region, features['stems'], n, traces)
        q.update(tm_score_estimate=_tm(Y[k, cb], X[reference, ca], n), matched_c3=len(ca),
                 pair_f1=round(2*len(pairs & current)/size, 4) if size else None,
                 pairs=sorted(current), gained=sorted(current - pairs), lost=sorted(pairs - current),
                 stacks=values.get('n_stacks'), h_bond_candidates=contacts, **_features(current),
                 passed=validation.get('passed'), severe_clashes=validation.get('severe_clashes'),
                 overlaps_per_1000=values.get('overlaps_per_1000'), dg2d_kcal_mol=values.get('dg2d'))
        # A change in stem length can leave the total stem count unchanged.
        for key in ('stems', 'hairpin_loops'):
            q[key + '_gained'] = [item for item in q[key] if item not in features[key]]
            q[key + '_lost'] = [item for item in features[key] if item not in q[key]]
        q['edited_sites'] = [
            {**v, 'displacement_A': q['displacement_A'][v['pos'] - 1] if 'displacement_A' in q else None,
             'local_rmsd_5nt_A': q['local_rmsd_5nt_A'][v['pos'] - 1] if 'local_rmsd_5nt_A' in q else None}
            for v in result.get('variants', [])]
        q['pair_type_changes'] = [
            {'positions': [i, j], 'from': doc['sequence'][i-1] + doc['sequence'][j-1],
             'to': other['sequence'][i-1] + other['sequence'][j-1]}
            for i, j in sorted(pairs & current)
            if any(doc['sequence'][p-1] != other['sequence'][p-1] for p in (i, j))]
        result['models'].append({'model': k + 1, 'label': conf['label'], 'dbn': conf['dbn'],
            'structure_quality': q,
            'prediction_confidence': {'source': confidence['version'], **confidence['conformations'][k]}
                                     if confidence else None,
            'experimental_consistency': {key: col[k] for key, col in columns.items()}})
    return result
