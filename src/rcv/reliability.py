"""How much of a structure can be trusted, helix by helix and loop by loop.

RCV shows one **reliability index** per nucleotide, on the 0-100 scale the field reads as pLDDT:

* a structure from AlphaFold 3 (or any file whose B-factor column holds a pLDDT) carries its own value;
* anything else - an RCV prediction, a model from elsewhere, an experimental structure - is scored by the
  RCV confidence model, which predicts the lDDT that nucleotide would have against the true structure.
  That is the same quantity pLDDT estimates, so the two are shown on one scale and with one set of colours.

The reason this file exists is the second half: **one number for a whole RNA hides the thing that matters.**
A helix is the part of an RNA that a prediction gets right; a loop, a bulge, a junction linker and a free
end are the parts it gets wrong, and they are also the parts a protein binds. Measured on the benchmark
the confidence model was evaluated against (models never seen in its training, `docs/V07_VALIDATION.md`):

        paired nucleotides (stems)      true lDDT 0.56 - 0.63
        unpaired nucleotides (loops)    true lDDT 0.30 - 0.32

so the helices of a typical engine model are about twice as accurate as its loops. The index reproduces
that split (it reads 0.58 for stems and 0.32 for loops on the same set), which is why RCV reports the two
separately rather than averaging them into one comforting number.

The index is *not* recalibrated: measured on the held-out split it is already nearly unbiased for models
(mean predicted 0.47 against a true 0.46), and a monotone calibration fitted on the development split did
not improve it (mean absolute error 0.117 to 0.121). It is biased in one place, and the interface says so:
an **experimental** structure scores about 86 rather than 100, because the model's top end is compressed.
"""
from __future__ import annotations

import numpy as np

from .insight import conf_dbn

# the bands of the AlphaFold convention, which the colour scheme uses for a pLDDT that came from there
ALPHAFOLD_BANDS = ((90, 'very high'), (70, 'confident'), (50, 'low'), (0, 'very low'))
# the bands of the RCV confidence model, chosen when it was built and checked blind on CASP16
# (true lDDT 0.42 / 0.59 / 0.69 / 0.71 for very low / low / medium / high)
RCV_BANDS = ((80, 'high'), (65, 'medium'), (50, 'low'), (0, 'very low'))
ELEMENTS = ('stem', 'hairpin', 'internal', 'bulge', 'multi', 'exterior')
# what the index was measured to mean, per region, on the held-out benchmark (engine models)
MEASURED = {'stem_true_lddt': [0.56, 0.63], 'loop_true_lddt': [0.30, 0.32],
            'per_nucleotide_r': {'dev': 0.835, 'test': 0.754},
            'per_nucleotide_r_stem': {'dev': 0.714, 'test': 0.605},
            'per_nucleotide_r_loop': {'dev': 0.698, 'test': 0.541},
            'native_structures': 86}


def bands_for(source):
    return ALPHAFOLD_BANDS if source == 'alphafold3' else RCV_BANDS


def band_of(value, bands):
    for lo, name in bands:
        if value >= lo:
            return name
    return bands[-1][1]


def elements_of(doc, k):
    """The structure element of every nucleotide of conformation k ('stem', 'hairpin', ...)."""
    from rnafold3d.rnp.rnaside import classify
    from rnafold3d.annotate import dotbracket_to_pairs
    dbn = conf_dbn(doc, k)
    pairs = [(i - 1, j - 1) for i, j in dotbracket_to_pairs(dbn)]
    elements, _ = classify(len(doc['sequence']), pairs)
    return elements


def report(doc, confidence_of):
    """The reliability index of every conformation, split by region. `confidence_of` is the server's."""
    conf = confidence_of(doc)
    if not conf.get('available'):
        return {'available': False}
    source = (conf.get('info') or {}).get('source', 'rcv')
    bands = bands_for(source)
    out = []
    for k, c in enumerate(conf['conformations']):
        vals = np.array([v if v is not None else np.nan for v in c['per_residue']], float)
        elements = elements_of(doc, k)
        if len(elements) != len(vals):
            elements = (elements + ['exterior'] * len(vals))[:len(vals)]
        stem = np.array([e == 'stem' for e in elements], bool)
        by_element = {}
        for e in ELEMENTS:
            sel = np.array([x == e for x in elements], bool)
            if sel.any():
                by_element[e] = {'n': int(sel.sum()), 'mean': round(float(np.nanmean(vals[sel])), 1),
                                 'min': round(float(np.nanmin(vals[sel])), 1),
                                 'max': round(float(np.nanmax(vals[sel])), 1)}
        counts = {name: 0 for _lo, name in bands}
        for v in vals:
            if np.isfinite(v):
                counts[band_of(v, bands)] += 1
        worst = _worst_runs(vals, elements, bands)
        out.append({
            'conformation': k,
            'label': doc['conformations'][k].get('label') or f'conformation {k + 1}',
            'overall': round(float(np.nanmean(vals)), 1),
            'stem': round(float(np.nanmean(vals[stem])), 1) if stem.any() else None,
            'flexible': round(float(np.nanmean(vals[~stem])), 1) if (~stem).any() else None,
            'by_element': by_element,
            'bands': counts,
            'band_shares': {k2: round(v / max(len(vals), 1), 3) for k2, v in counts.items()},
            'weakest': worst,
            'per_residue': [None if not np.isfinite(v) else round(float(v), 1) for v in vals],
            'elements': elements,
        })
    best = max(out, key=lambda r: r['overall']) if out else None
    return {'available': True, 'source': source, 'scale': [0, 100],
            'label': (conf.get('info') or {}).get('label', 'Reliability (predicted lDDT)'),
            'bands': [{'min': lo, 'label': name} for lo, name in bands],
            'conformations': out, 'best': best['conformation'] if best else None,
            'measured': MEASURED, 'info': conf.get('info') or {},
            'verdict': _verdict(out, source)}


def _worst_runs(vals, elements, bands, limit=4, span=3):
    """The weakest stretches: runs of at least `span` nucleotides in the lowest band."""
    low = bands[-2][0] if len(bands) > 1 else 50
    out, run = [], []
    for i, v in enumerate(vals):
        if np.isfinite(v) and v < low:
            run.append(i)
            continue
        if len(run) >= span:
            out.append(run)
        run = []
    if len(run) >= span:
        out.append(run)
    out.sort(key=lambda r: float(np.nanmean(vals[r])))
    return [{'start': r[0], 'end': r[-1], 'mean': round(float(np.nanmean(vals[r])), 1),
             'element': elements[r[0]] if r[0] < len(elements) else 'exterior'} for r in out[:limit]]


def _verdict(rows, source):
    if not rows:
        return ''
    r = rows[0]
    if r['stem'] is None or r['flexible'] is None:
        return f'Mean reliability {r["overall"]:.0f} of 100.'
    gap = r['stem'] - r['flexible']
    where = 'AlphaFold 3 (its own pLDDT)' if source == 'alphafold3' else 'the RCV confidence model'
    text = (f'Reliability {r["overall"]:.0f} of 100 overall, from {where}: {r["stem"]:.0f} in the helices and '
            f'{r["flexible"]:.0f} in the loops and free ends.')
    if gap >= 10:
        text += (' The helices are the trustworthy part of this model and the flexible parts are not, '
                 'which is the usual shape of an RNA prediction: a loop has no pairs to hold it, and its '
                 'shape often depends on what binds it.')
    elif gap <= -5:
        text += ' Unusually, the loops score higher than the helices here; look at the helices before using them.'
    else:
        text += ' The two parts score alike, which is uncommon for a predicted RNA.'
    return text
