"""Reading a docking run: where on the RNA, which conformation, and what the protein does to the RNA.

Four questions, each with its own function, and each with an answer that says how far it can be trusted:

**Where does it bind?** `footprint` turns the kept poses into a contact frequency per nucleotide - how
often that nucleotide is touched among the poses that survived - which is the honest form of a binding
site: not one pose, but what the poses agree on.

**Is that the site it should be?** `mapping` compares the footprint with what the user expects: a
sequence motif (the AUUGCAC of a U1A loop, a UGCAUG, a polypyrimidine run), a list of nucleotides, or a
structure element. It returns precision, recall and F1 against that site, and where the best match of the
motif is - the number this package calls the **mapping score**.

**Which conformation does it bind?** `conformation_table` puts the conformations of the RNA-only
prediction next to their docking score, so that the answer is *the protein binds conformation 4, which
the prediction ranked fourth and which holds its loop open* rather than a single number.

**Does the protein hold the RNA together?** `stability` asks three measurable things: what the fold has
to pay to leave the bound nucleotides unpaired (ViennaRNA, with and without the footprint forced open),
how much of the ensemble is compatible with the complex, and how much of the interface lies on the parts
of the RNA that the prediction is least sure about. An RNA whose loop is pinned by a protein is more
defined than the same RNA alone; that is a statement about the complex, not a new prediction of the RNA.
"""
from __future__ import annotations

import numpy as np

IUPAC = {'A': 'A', 'C': 'C', 'G': 'G', 'U': 'U', 'T': 'U', 'R': 'AG', 'Y': 'CU', 'S': 'CG', 'W': 'AU',
         'K': 'GU', 'M': 'AC', 'B': 'CGU', 'D': 'AGU', 'H': 'ACU', 'V': 'ACG', 'N': 'ACGU'}


def footprint(poses, n, top=None, weighted=True):
    """How often each nucleotide is at the interface among the kept poses (0 to 1).

    `poses` are the scored results (each with `interface_nucleotides`). With `weighted`, a pose counts by
    its cluster size, since a site found from many starting points is the one the search agrees on.
    """
    out = np.zeros(int(n))
    use = poses[:top] if top else poses
    total = 0.0
    for p in use:
        w = float(p.get('cluster_size', 1)) if weighted else 1.0
        total += w
        for i in p.get('interface_nucleotides') or []:
            if 0 <= int(i) < len(out):
                out[int(i)] += w
    return (out / total) if total else out


def motif_sites(sequence, motif):
    """Every place an IUPAC motif matches the sequence: [(start, end)] (0-based, end inclusive)."""
    seq = str(sequence).upper().replace('T', 'U')
    m = str(motif).upper().replace('T', 'U')
    sets = [IUPAC.get(c, 'ACGU') for c in m]
    out = []
    for i in range(0, len(seq) - len(m) + 1):
        if all(seq[i + k] in sets[k] for k in range(len(m))):
            out.append((i, i + len(m) - 1))
    return out


def mapping(fp, sequence, expected=None, motif=None, threshold=0.25, elements=None, element=None):
    """The mapping score: how well the footprint lands on the site the user expects.

    `expected` a list of nucleotide indices, `motif` an IUPAC string (the best-matching occurrence is
    used), `element` one of 'stem' / 'hairpin' / ... with `elements` from the RnaTarget. Returns
    precision, recall, F1 (the mapping score), the site used and, for a motif, every match with its own F1.
    """
    fp = np.asarray(fp, float)
    found = set(int(i) for i in np.nonzero(fp >= threshold)[0])
    sites, chosen, per_site = [], None, []
    if expected:
        sites = [sorted(int(i) for i in expected)]
    elif motif:
        sites = [list(range(a, b + 1)) for a, b in motif_sites(sequence, motif)]
    elif element and elements:
        sites = [[i for i, e in enumerate(elements) if e == element]]
    if not sites:
        return {'available': False, 'reason': 'no expected site was given, or the motif does not occur',
                'footprint_nucleotides': sorted(found)}
    for site in sites:
        s = set(site)
        hit = len(found & s)
        precision = hit / max(len(found), 1)
        recall = hit / max(len(s), 1)
        f1 = 2 * precision * recall / max(precision + recall, 1e-9)
        per_site.append({'site': site, 'start': min(site) if site else None, 'end': max(site) if site else None,
                         'precision': round(precision, 3), 'recall': round(recall, 3),
                         'mapping_score': round(f1, 3), 'overlap': hit})
    per_site.sort(key=lambda r: -r['mapping_score'])
    chosen = per_site[0]
    return {'available': True, 'mapping_score': chosen['mapping_score'], 'precision': chosen['precision'],
            'recall': chosen['recall'], 'site': chosen['site'], 'matches': per_site,
            'footprint_nucleotides': sorted(found), 'threshold': threshold,
            'what': ('motif ' + str(motif)) if motif else ('element ' + str(element)) if element else 'the given site'}


def conformation_table(result, ranks=None, populations=None):
    """The conformations next to their docking score, in the ensemble's own order.

    `ranks`: how the RNA-only prediction ranked each conformation (default: the order they come in).
    `populations`: a share per conformation, when the ensemble has one (the Switch tab's states).
    """
    rows = []
    best = min((c['best'] for c in result['conformations'] if c['best'] is not None), default=None)
    for c in result['conformations']:
        k = c['conformation']
        rows.append({'conformation': k, 'label': c.get('label') or f'conformation {k + 1}',
                     'prediction_rank': (ranks[k] if ranks else k + 1),
                     'population': (populations[k] if populations else None),
                     'score': c['best'], 'poses': len(c['poses']),
                     'cluster_size': (c['poses'][0]['cluster_size'] if c['poses'] else 0),
                     'gap_to_best': (None if c['best'] is None or best is None else round(c['best'] - best, 2)),
                     'composition': c.get('composition'),
                     'single_stranded_share': (c['poses'][0].get('single_stranded_share') if c['poses'] else None)})
    rows.sort(key=lambda r: (r['score'] is None, r['score']))
    chosen = rows[0] if rows else None
    out = {'rows': rows, 'chosen': chosen}
    if chosen is not None and len(rows) > 1:
        out['margin'] = round((rows[1]['score'] - chosen['score']), 2) if rows[1]['score'] is not None else None
        out['agrees_with_prediction'] = bool(chosen['prediction_rank'] == 1)
        within = [r for r in rows if r['score'] is not None and r['score'] <= chosen['score'] + 2.0]
        out['conformations_within_2'] = len(within)
    return out


def opening_cost(sequence, site, temperature=37.0, sodium=1.021, magnesium=0.0):
    """What the fold pays to leave the bound nucleotides unpaired (kcal/mol), by ViennaRNA.

    The ensemble free energy of the RNA with those nucleotides forced single-stranded, minus the
    unconstrained one. Zero means the protein binds a part that is open anyway; a large positive number
    means the protein has to pull the structure apart, and must pay for it in binding energy.
    """
    try:
        import RNA
    except ImportError:
        return None
    seq = str(sequence).upper().replace('T', 'U')
    md = RNA.md()
    md.temperature = float(temperature)
    try:
        md.salt = float(sodium)
    except Exception:                                   # older ViennaRNA without a salt model
        pass
    free = RNA.fold_compound(seq, md)
    _, g0 = free.pf()
    held = RNA.fold_compound(seq, md)
    for i in sorted(set(int(x) for x in site)):
        if 0 <= i < len(seq):
            held.hc_add_up(i + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
    _, g1 = held.pf()
    return {'free_energy': round(float(g0), 2), 'with_site_open': round(float(g1), 2),
            'cost': round(float(g1 - g0), 2)}


def stability(result, target, sequence, poses=None, reliability=None, rmsf=None, temperature=37.0,
              conditions=None):
    """Does the protein make the RNA more defined than it is on its own?

    Three measurements and one sentence. Nothing here is an affinity or a melting temperature.
    """
    poses = poses if poses is not None else (result['conformations'][result['best_conformation']]['poses']
                                             if result.get('conformations') else [])
    n = len(sequence)
    fp = footprint(poses, n)
    site = [int(i) for i in np.nonzero(fp >= 0.25)[0]]
    stem = np.asarray(target.stem, bool)
    flexible_site = [i for i in site if not stem[i]]
    out = {'footprint': fp.round(3).tolist(), 'site': site,
           'site_flexible': flexible_site, 'site_stem': [i for i in site if stem[i]],
           'flexible_share': round(len(flexible_site) / max(len(site), 1), 3)}
    # 1. what the fold pays to keep that site open
    cost = opening_cost(sequence, site, temperature=temperature) if site else None
    out['opening_cost'] = cost
    # 2. how much of the ensemble is compatible with the complex
    table = conformation_table(result)
    out['conformations'] = table
    scores = [r['score'] for r in table['rows'] if r['score'] is not None]
    if scores:
        out['score_spread'] = round(max(scores) - min(scores), 2)
        out['selective'] = bool(len(scores) > 1 and (scores[1] - scores[0]) >= 1.0)
    # 3. the parts of the RNA the protein pins down, and how sure the prediction was about them
    if reliability is not None and len(reliability) == n:
        rel = np.asarray(reliability, float)
        out['reliability'] = {
            'overall': round(float(rel.mean()), 1),
            'stem': round(float(rel[stem].mean()), 1) if stem.any() else None,
            'flexible': round(float(rel[~stem].mean()), 1) if (~stem).any() else None,
            'at_the_interface': round(float(rel[site].mean()), 1) if site else None,
            'flexible_at_the_interface': round(float(rel[flexible_site].mean()), 1) if flexible_site else None,
        }
    if rmsf is not None and len(rmsf) == n:
        r = np.asarray(rmsf, float)
        out['rmsf'] = {'overall': round(float(r.mean()), 2),
                       'stem': round(float(r[stem].mean()), 2) if stem.any() else None,
                       'flexible': round(float(r[~stem].mean()), 2) if (~stem).any() else None,
                       'pinned_by_the_protein': round(float(r[flexible_site].mean()), 2) if flexible_site else None}
    out['verdict'] = _verdict(out, len(site))
    return out


def _verdict(out, n_site):
    """One careful sentence about what the complex does for the RNA."""
    if not n_site:
        return 'No pose touches the RNA often enough to call it a site.'
    parts = []
    flex = len(out['site_flexible'])
    stem = len(out['site_stem'])
    parts.append(f'The protein covers {n_site} nucleotides: {flex} in loops or free ends and {stem} in helices.')
    cost = out.get('opening_cost')
    if cost is not None:
        c = cost['cost']
        if c < 0.5:
            parts.append(f'Keeping that site single-stranded costs the fold {c:.1f} kcal/mol, so the protein '
                         'binds a shape the RNA takes anyway: binding should not have to pull the structure apart.')
        elif c < 3.0:
            parts.append(f'Keeping that site single-stranded costs the fold {c:.1f} kcal/mol, which binding has to pay.')
        else:
            parts.append(f'Keeping that site single-stranded costs the fold {c:.1f} kcal/mol: the protein would have '
                         'to open a structured region, and a complex of that kind is only formed when binding is strong.')
    rm = out.get('rmsf') or {}
    if rm.get('pinned_by_the_protein') is not None and rm.get('stem') is not None:
        parts.append(f'Across the ensemble the nucleotides it pins move {rm["pinned_by_the_protein"]:.1f} A '
                     f'against {rm["stem"]:.1f} A in the helices, so the complex fixes the part of this RNA that '
                     'is otherwise undetermined.')
    rel = out.get('reliability') or {}
    if rel.get('flexible_at_the_interface') is not None and rel.get('stem') is not None:
        parts.append(f'The prediction itself is least sure there (reliability {rel["flexible_at_the_interface"]:.0f} '
                     f'against {rel["stem"]:.0f} in the helices), which is the limit of this result: the bound '
                     'conformation of a loop is what the docking proposes, not what the prediction knew.')
    rows = ((out.get('conformations') or {}).get('rows')) or []
    if len(rows) > 1:
        if out.get('selective'):
            parts.append('One conformation scores clearly better than the others, which is what a protein that '
                         'selects a shape of this RNA would do.')
        else:
            parts.append('The conformations score within about a unit of each other, so this run does not single '
                         'one of them out.')
    return ' '.join(parts)
