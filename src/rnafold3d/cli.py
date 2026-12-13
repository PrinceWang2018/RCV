"""Command-line interface for the v2 engine.

    python -m rnafold3d predict  --fasta x.fa [--dbn x.dbn] --models 5 --seed 42 --out run_001 [--workers 8]
    python -m rnafold3d validate run_001/conformations/conf_001.pdb [more.pdb ...]
    python -m rnafold3d ss       --fasta x.fa            # secondary-structure hypotheses only
    python -m rnafold3d import   model1.pdb model2.cif --out ens/   # package external conformers
    python -m rnafold3d view     [run_001 | models.pdb ...] [--demo]  # opens the RCV app
    python -m rnafold3d pockets  structure.pdb               # where a compound could bind
    python -m rnafold3d dock     --receptor rna.pdb --ligand compound.sdf --pocket 1 --out poses.sdf
"""
import os as _os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    _os.environ.setdefault(_v, '1')   # one BLAS thread per process; parallelism is across trajectories

import argparse
import glob
import json
import os
import re
import sys

from .predict import PredictConfig, predict, read_fasta, read_dbn, normalize_sequence


def expand_files(files):
    """Wildcards expanded here too (the Windows shells pass model_*.pdb on unexpanded); model_2 before model_10."""
    out = []
    for f in files:
        if any(c in f for c in '*?[') and not os.path.exists(f):
            hits = glob.glob(os.path.expanduser(f))
            if not hits:
                raise FileNotFoundError(f'no files match {f}')
            out += sorted(hits, key=lambda h: [int(t) if t.isdigit() else t.lower() for t in re.split(r'(\d+)', h)])
        else:
            out.append(f)
    return out


def _predict(a):
    for flag, value, low in (('--models', a.models, 1), ('--trajectories', a.trajectories, 0), ('--workers', a.workers, 1),
                             ('--max-structures', a.max_structures, 1), ('--seed', a.seed, 0), ('--steps', a.steps, 0)):
        if value < low:
            raise ValueError(f'{flag} must be {low} or more, not {value}'
                             + (' (0 lets the engine choose)' if low == 0 and flag != '--seed' else ''))
    if a.fasta:
        name, seq = read_fasta(a.fasta)
    else:
        name, seq = a.name, a.sequence
    from . import modifications as modmod
    mods = []
    if modmod.has_notation(seq):                 # GGC[m6A]CU[Y]A*G: modified nucleotides in the sequence
        seq, mods, problems = modmod.parse(seq)
        if problems:
            raise ValueError('sequence: ' + '; '.join(problems))
    for item in (getattr(a, 'modifications', '') or '').replace(' ', '').split(','):
        if item:
            pos, _, code = item.partition(':')
            if not pos.isdigit() or not code:
                raise ValueError(f'--modifications: {item!r} is not POSITION:CODE (for example 4:m6A,12:Y); '
                                 'the codes are listed by "rnafold3d modifications"')
            mods.append({'pos': int(pos), 'code': code})
    seq = normalize_sequence(seq)
    dbn = read_dbn(a.dbn, len(seq)) if a.dbn else (a.structure or None)
    extra = {'modifications': tuple(modmod.normalize(mods, seq))} if mods else {}
    if getattr(a, 'job_json', None):
        with open(a.job_json, encoding='utf-8') as f:
            job = json.load(f)
        # added to the options above: the modified nucleotides of the sequence stay (they were lost here until 0.7.6,
        # so a pull exploration of a modified RNA sampled the unmodified one)
        extra.update({k: (tuple(job[k]) if isinstance(job[k], list) else job[k])
                      for k in ('seed_structures', 'pull_restraints', 'relax_steps', 'max_structures', 'mfe_share',
                                'reactivities', 'alignment') if k in job})
        if 'save_candidates' in job:
            extra['save_candidates'] = bool(job['save_candidates'])
    if a.shape:
        from .ss import read_reactivities
        extra['reactivities'] = tuple(read_reactivities(a.shape, len(seq)))
    if a.alignment:
        from .ss import read_alignment
        extra['alignment'] = tuple(read_alignment(a.alignment, seq))
    for key in ('reactivities', 'alignment'):
        if key in extra:
            extra[key] = tuple(extra[key])
    cfg = PredictConfig(n_models=a.models, trajectories=a.trajectories, seed=a.seed,
                        max_structures=extra.pop('max_structures', a.max_structures),
                        workers=a.workers, anneal_steps=a.steps, temperature=a.temperature,
                        cluster_rmsd=a.cluster_rmsd, templates=a.templates, template_cutoff=a.template_cutoff,
                        template_exclude=tuple(x for x in a.template_exclude.replace(' ', '').split(',') if x),
                        template_models=tuple(a.template_model or ()), family=a.family,
                        pseudoknots=a.pseudoknots, fragments=a.fragments, domains=a.domains,
                        zrna=a.zrna, zrna_salt=a.zrna_salt, zrna_binder=a.zrna_binder, **extra)
    m = predict(seq, a.out, name=name, dbn=dbn, config=cfg, log=None if a.quiet else print)
    print(json.dumps({'out': a.out, 'conformers': len(m['conformers']), **m['statistics']}, indent=1))
    return 0 if m['conformers'] else 2


def _modifications(a):
    from .modifications import catalogue
    cat = catalogue()
    if a.json:
        print(json.dumps(cat, indent=1, ensure_ascii=False))
        return 0
    for e in cat['entries']:
        partners = '-' if e['partners'] is None else ('blocked' if e['pairing'] == 'blocked' else '/'.join(e['partners']))
        print(f"{e['code']:10s} {e['parent']}  {e['ccd'] or '-':4s} {e['pairing']:10s} {partners:8s} {e['name']}")
    return 0


def _validate(a):
    from .structure_io import read_structure
    from .checks import validate_model
    from .build import atom_order
    status = 0
    for path in a.files:
        chains, _ = read_structure(path)
        for cid, ch in chains.items():
            if a.chain and cid != a.chain:
                continue
            rm = ch.residue_map()
            n = len(ch.sequence)
            res = [{k: v for k, v in (rm[i + 1].atoms.items() if i + 1 in rm else []) if k in atom_order(ch.sequence[i])}
                   for i in range(n)]
            rep = validate_model(ch.sequence, res)
            print(json.dumps({'file': str(path), 'chain': cid, 'length': n, 'passed': rep['passed'],
                              'issue_counts': rep['issue_counts'], 'severe_clashes': rep['severe_clashes'],
                              'sugar_puckers': rep['sugar_puckers']}))
            status |= 0 if rep['passed'] else 1
    return status


def _ss(a):
    from .ss import predict_structures
    name, seq = read_fasta(a.fasta) if a.fasta else (a.name, a.sequence)
    hyps, meta = predict_structures(normalize_sequence(seq), a.max_structures, a.temperature)
    print(json.dumps({'name': name, 'method': meta,
                      'hypotheses': [{k: v for k, v in h.items() if k != 'pairs'} for h in hyps]}, indent=1))
    return 0


def _import(a):
    from .ensemble_io import import_ensemble
    m = import_ensemble(a.files, a.out, name=a.name, chain_id=a.chain)
    print(json.dumps({'out': a.out, 'conformers': len(m['conformers']),
                      'valid': sum(bool(c['validation'] and c['validation']['passed']) for c in m['conformers'])}, indent=1))
    return 0


def _view(a):
    """Compatibility: `rnafold3d view` opens the RCV application."""
    from rcv.app import parser, run
    argv = list(a.paths) + ['--port', str(a.port)]
    if a.no_browser:
        argv += ['--shell', 'none']
    elif a.browser_tab:
        argv += ['--shell', 'browser']
    if a.demo:
        argv.append('--demo')
    if a.runs_dir:
        argv += ['--projects-dir', a.runs_dir]
    if a.chain:
        argv += ['--chain', a.chain]
    if a.verbose:
        argv.append('--verbose')
    return run(parser().parse_args(argv))


def _export_view(a):
    from rcv.app import _export_document
    argv = list(a.paths) + ['--out', a.out] + (['--chain', a.chain] if a.chain else []) + (['--name', a.name] if a.name else [])
    return _export_document(argv)


def _pockets(a):
    """Pockets of a structure: where a compound could bind (rnafold3d.screening.pockets)."""
    import numpy as np

    from rnafold3d.screening import pockets as P
    from rnafold3d.screening.receptor import Receptor
    rec = Receptor.from_pdb(a.structure, chain=a.chain)
    found = P.find(rec.xyz, elements=rec.element, residue_of=rec.residue, burial_min=a.burial_min,
                   keep_points=bool(a.out_map), top=a.top)
    if not found:
        print('no pocket of at least %.0f A^3 found' % P.MIN_VOLUME)
        return 0
    names = {int(r): f'{rec.resname[k]}{rec.name[k] and ""}' for k, r in enumerate(rec.residue)}
    print(f'{len(found)} pockets in {a.structure}')
    for p in found:
        res = ','.join(str(r + 1) for r in p['residues'][:24]) + ('…' if len(p['residues']) > 24 else '')
        print(f"  {p['id']:2d}  {p['volume']:7.0f} A^3  enclosed {100 * p['burial']:3.0f}%  score {p['score']:.2f}"
              f"  centre {p['center'][0]:7.1f}{p['center'][1]:8.1f}{p['center'][2]:8.1f}"
              f"{'  (a groove rather than a pocket)' if p['wide'] else ''}\n      lining residues: {res}")
    if a.json:
        import json as _json
        with open(a.json, 'w', encoding='utf-8') as fh:
            _json.dump([{k: v for k, v in p.items() if k != 'points'} for p in found], fh, indent=1)
        print(f'written to {a.json}')
    if a.out_map:
        with open(a.out_map, 'w', encoding='utf-8') as fh:     # the pocket points as a PDB of pseudo-atoms
            for p in found:
                for n, (x, y, z) in enumerate(np.asarray(p['points'])[::4]):
                    fh.write(f'HETATM{n % 99999 + 1:5d}  C   PKT P{p["id"]:3d}    '
                             f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00{p["score"]:6.2f}           C\n')
        print(f'pocket points written to {a.out_map}')
    return 0


def _dock(a):
    """Dock one or more compounds into a pocket of an RNA (rnafold3d.screening)."""
    import numpy as np

    from rnafold3d.screening import chem, dock as D, grid as G, pockets as P
    from rnafold3d.screening.receptor import Receptor, read_complex
    if a.from_complex:
        rec, found_ligands = read_complex(a.receptor, chain=a.chain)
    else:
        rec, found_ligands = Receptor.from_pdb(a.receptor, chain=a.chain), []
    compounds = chem.read(a.ligand) if a.ligand else found_ligands
    compounds = [m for m in compounds if len(m) and 'error' not in m.properties]
    if not compounds:
        raise ValueError('no compound could be read')
    if a.centre:
        box = {'centre': [float(x) for x in a.centre.split(',')], 'size': a.size}
        where = f'box of {a.size:.0f} A at {a.centre}'
    elif a.site_of:
        ref = [m for m in found_ligands if m.properties.get('residue') == a.site_of]
        if not ref:
            raise ValueError(f'{a.site_of} is not a compound in this file')
        span = float((ref[0].xyz.max(0) - ref[0].xyz.min(0)).max())
        box = {'centre': ref[0].xyz.mean(0), 'size': span + 2 * a.pad}
        where = f'the site of {a.site_of}'
    else:
        found = P.find(rec.xyz, elements=rec.element, residue_of=rec.residue)
        if not found:
            raise ValueError('no pocket found: give --centre x,y,z or --site-of RES')
        if not 1 <= a.pocket <= len(found):
            raise ValueError(f'this structure has {len(found)} pockets, not {a.pocket}')
        box = {'pocket': found[a.pocket - 1]}
        where = (f'pocket {a.pocket} of {len(found)} ({found[a.pocket - 1]["volume"]:.0f} A^3, score '
                 f'{found[a.pocket - 1]["score"]:.2f})')
    grid = G.Grid.for_pocket(rec, pad=a.pad, **box)
    print(f'receptor {len(rec)} atoms, {len(rec.ring_centre)} bases; docking into {where}; {grid!r}')
    rows, out_mols, out_props = [], [], []
    for m in compounds[:a.limit]:
        poses = D.dock(m, grid, receptor=rec, exhaustiveness=a.exhaustiveness, seed=a.seed, n_poses=a.poses)
        if not poses:
            continue
        best = poses[0]
        rows.append((m, poses))
        print(f'  {m.name or "compound":24s} {len(m):3d} atoms {m.n_rotatable} rotatable  '
              f'score {best.score:7.2f}  ({len(poses)} poses kept)')
        for n, p in enumerate(poses):
            out_mols.append(m)
            out_props.append({'pose': n + 1, 'score': round(p.score, 3), 'compound': m.name,
                              'grid_score': round(p.grid_score, 3)})
    if a.out and rows:
        chem.write_sdf([m for m in out_mols], a.out, xyz=[p.xyz for _m, ps in rows for p in ps],
                       properties=out_props)
        print(f'{len(out_props)} poses written to {a.out}')
    print('Scores rank poses and compounds; they are not affinities and not kcal/mol.')
    return 0


def _parse_residue_list(text, numbers=None):
    """'5-12,20' as 0-based indices; `numbers` maps the file's own numbering when it is given."""
    out = []
    for part in str(text or '').replace(' ', '').split(','):
        if not part:
            continue
        if '-' in part[1:]:
            lo, hi = part.split('-', 1)
            vals = range(int(lo), int(hi) + 1)
        else:
            vals = [int(part)]
        for v in vals:
            if numbers and v in numbers:
                out.append(numbers.index(v))
            else:
                out.append(v - 1)
    return sorted({i for i in out if i >= 0})


def _rna_targets(path, chain=None, conformation=0, log=print):
    """Every conformation of the RNA as an `RnaTarget`: an .rcv ensemble, or the models of a structure file."""
    from pathlib import Path

    from rnafold3d.rnp.rnaside import RnaTarget
    p = Path(path)
    if p.suffix.lower() == '.rcv':
        from rcv import rcvfile
        doc, _, _ = rcvfile.read(p)
        coords = rcvfile.doc_coords(doc)
        n = len(doc['conformations'])
        which = range(n) if not conformation else [conformation - 1]
        return [RnaTarget.from_document(doc, coords, k) for k in which], doc
    text = p.read_text(errors='replace')
    looks_cif = '_atom_site.' in text[:400000] or text.lstrip().startswith('data_')
    models = []
    if looks_cif:
        from rnafold3d.rnp.protein import _cif_atoms
        ids = []
        from rnafold3d.structure_io import parse_cif
        site = parse_cif(text).get('_atom_site') or {}
        if 'pdbx_PDB_model_num' in site:
            seen = []
            for m in site['pdbx_PDB_model_num']:
                if m not in seen:
                    seen.append(m)
            ids = seen
        models = ids or [None]
    else:
        import re as _re
        ids = _re.findall(r'^MODEL\s+(\d+)', text, _re.M)
        models = [int(m) for m in ids] or [None]
    if conformation:
        models = [models[conformation - 1]]
    out = []
    for m in models[:60]:
        out.append(RnaTarget.from_structure(text=text, chain=chain, model=m, label=p.name))
    return out, None


def write_complex(path, target, protein, remarks=()):
    """The RNA and the docked protein as one PDB file (chain R for the RNA, P for the protein)."""
    lines = [f'REMARK   {r}'[:80] for r in remarks]
    serial = 1

    def number(v, fallback):
        """A residue number as an integer; files and documents give it as a string often enough."""
        try:
            return int(str(v).strip() or fallback)
        except (TypeError, ValueError):
            return int(fallback)

    def atom(name, resname, chain, resnum, xyz, element):
        """One ATOM record in the columns the format fixes (13-16 name, 18-20 residue, 22 chain, 31-54 xyz)."""
        nonlocal serial
        nm = name[:4] if len(name) >= 4 else f' {name:<3s}'
        lines.append(f'ATOM  {serial % 100000:5d} {nm:4s} {resname[:3]:>3s} {str(chain)[:1]:1s}'
                     f'{int(resnum) % 10000:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}'
                     f'  1.00  0.00          {element[:2]:>2s}')
        serial += 1

    rec = target.receptor
    res = [int(x) for x in rec.residue]
    for k in range(len(rec.xyz)):
        i = res[k]
        atom(str(rec.name[k]).strip(), str(rec.resname[k]).strip(), 'R',
             number(target.numbers[i] if i < len(target.numbers) else i + 1, i + 1),
             rec.xyz[k], rec.element[k])
    lines.append('TER')
    for k in range(len(protein.xyz)):
        i = int(protein.residue[k])
        atom(protein.name_of[k], protein.res_name[i], 'P', number(protein.res_number[i], i + 1),
             protein.xyz[k], protein.element[k])
    lines.append('TER')
    lines.append('END')
    from pathlib import Path
    Path(path).write_text('\n'.join(lines) + '\n')


def _rnpdock(a):
    """Dock a protein onto an RNA ensemble (rnafold3d.rnp): stems rigid, loops flexible."""
    import json
    import os

    from rnafold3d.rnp import dock as D, protein as PR, report as RP, potential as KB
    targets, doc = _rna_targets(a.rna, chain=a.rna_chain, conformation=a.conformation)
    chains = [c.strip() for c in a.protein_chains.split(',')] if a.protein_chains else None
    prot = PR.read_protein(a.protein, chains=chains)
    numbers = targets[0].numbers if targets else []
    site = tuple(_parse_residue_list(a.site, numbers)) if a.site else ()
    cores = a.cores or max(1, (os.cpu_count() or 2) // 2)
    cfg = D.DockConfig(exhaustiveness=a.exhaustiveness, keep_poses=a.poses, site=site, seed=a.seed,
                       workers=cores, flexible_loops=not a.rigid_loops, soft_loops=not a.hard_loops)
    info = prot.summary()
    print(f'protein {info["residues"]} residues, {info["atoms"]} atoms, net charge {info["net_charge"]:+.1f}'
          + (f', metals {", ".join(info["metals"])}' if info['metals'] else ''))
    t0 = targets[0]
    print(f'RNA {t0.n} nt, {t0.composition()["stem"]} in helices and {t0.composition()["flexible"]} in loops '
          f'or free ends, {len(targets)} conformation(s)')
    if not KB.available():
        print('note: the knowledge-based contact table is not installed; the score runs on its physical terms only')
    result = D.dock_ensemble(targets, prot, config=cfg, log=print)
    best_k = result['best_conformation']
    best = result['conformations'][best_k]
    print(f'\nbest: conformation {best_k + 1} of {len(targets)}, score {best["best"]:.2f}')
    for k, p in enumerate(best['poses'][:5]):
        print(f'  pose {k + 1}: score {p["score"]:7.2f}  cluster {p["cluster_size"]:3d}  '
              f'buried {p["buried_area"]["total"]:6.0f} A^2  contacts {p["contacts"]:4d}  '
              f'H-bonds {p["hydrogen_bonds"]:3d}  salt bridges {p["salt_bridges"]:2d}  '
              f'single-stranded {p["single_stranded_share"] * 100:3.0f}%')
    fp = RP.footprint(best['poses'], t0.n)
    mapped = RP.mapping(fp, t0.sequence, expected=site or None, motif=a.motif)
    if mapped.get('available'):
        print(f'mapping score ({mapped["what"]}): {mapped["mapping_score"]:.2f} '
              f'(precision {mapped["precision"]:.2f}, recall {mapped["recall"]:.2f})')
    stab = RP.stability(result, targets[best_k], t0.sequence, poses=best['poses'])
    print('\n' + stab['verdict'])
    table = RP.conformation_table(result)
    if len(targets) > 1:
        print('\nconformation  score   poses  single-stranded share')
        for row in table['rows']:
            print(f"  {row['conformation'] + 1:3d} (prediction rank {row['prediction_rank']:2d})  "
                  f"{row['score']:7.2f}  {row['poses']:3d}   {row['single_stranded_share']}")
    if a.out:
        payload = {'protein': info, 'rna': {'sequence': t0.sequence, 'elements': t0.elements,
                                            'composition': t0.composition()},
                   'result': _jsonable(result), 'mapping': mapped, 'stability': stab,
                   'conformations': table}
        with open(a.out, 'w') as fh:
            json.dump(payload, fh, indent=1)
        print(f'\nfull result written to {a.out}')
    if a.out_pdb and best['poses']:
        pose = best['poses'][0]
        placed = D._place(prot, pose['rotation'], pose['centroid'])
        tgt = pose.get('refined_target') or targets[best_k]
        write_complex(a.out_pdb, tgt, placed,
                      remarks=['RCV rnafold3d rnpdock: a ranking, not an affinity',
                               f'score {pose["score"]:.2f}, conformation {best_k + 1}'])
        print(f'best complex written to {a.out_pdb}')
    print('\nThe score ranks poses; it is not an affinity and not kcal/mol.')
    return 0


def _jsonable(obj):
    """numpy arrays and RnaTargets out of a result tree, so that it can be written as JSON."""
    import numpy as _np
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items() if k != 'refined_target'}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, _np.ndarray):
        return obj.tolist()
    if isinstance(obj, (_np.floating, _np.integer)):
        return obj.item()
    return obj


def _screen(a):
    """Screen a library against one or two conformations of an RNA (rnafold3d.screening.screen)."""
    import json

    from rnafold3d.screening import chem, pockets as P, screen as SC
    from rnafold3d.screening.receptor import read_complex

    def receptor_of(path, chain=None):
        rec, ligands = read_complex(path, chain=chain)
        return rec, ligands

    def site_of(rec, ligands, which):
        if a.centre:
            return SC.Site(centre=tuple(float(x) for x in a.centre.split(',')), size=a.size,
                           label=f'a box at {a.centre}')
        if a.site_of:
            ref = [m for m in ligands if a.site_of in m.properties.get('residues', [])]
            if not ref:
                raise ValueError(f'{a.site_of} is not a compound in the {which} structure')
            lining = P.lining_residues(ref[0].xyz, rec.xyz, rec.residue)
            return SC.Site.from_atoms(ref[0].xyz, pad=a.pad, label=f'the site of {a.site_of}', residues=lining)
        found = P.find(rec.xyz, elements=rec.element, residue_of=rec.residue, burial_min=a.burial_min)
        if not found:
            raise ValueError('no pocket found: give --centre x,y,z or --site-of RES')
        if not 1 <= a.pocket <= len(found):
            raise ValueError(f'the {which} structure has {len(found)} pockets, not {a.pocket}')
        p = found[a.pocket - 1]
        print(f'  {which}: pocket {a.pocket} of {len(found)}, {p["volume"]:.0f} A^3, '
              f'{len(p["residues"])} nucleotides lining it')
        return SC.Site.from_pocket(p, pad=a.pad)

    rec_a, lig_a = receptor_of(a.state_a, a.chain)
    site_a = site_of(rec_a, lig_a, 'state A')
    rec_b = site_b = None
    if a.state_b:
        rec_b, lig_b = receptor_of(a.state_b, a.chain)
        if not a.same_site:
            site_b = site_of(rec_b, lig_b, 'state B')
        elif site_a.residues:               # the same nucleotides, wherever they have moved to in B
            site_b = SC.match_pdb_site(site_a, rec_a, rec_b)
        else:                               # a box, not a pocket: the same box, since A and B are aligned
            site_b = site_a.fixed_partner()
    compounds = [m for m in chem.read(a.library) if len(m) and 'error' not in (m.properties or {})]
    if not compounds:
        raise ValueError('no compound could be read from the library')
    compounds = compounds[:a.limit]
    screen = SC.Screen(rec_a, site_a, rec_b, site_b, exhaustiveness=a.exhaustiveness, seed=a.seed,
                       n_poses=a.poses)
    jobs = SC.workers(a.jobs, per_worker_mb=120)
    screen.prepare()
    print(f'{len(compounds)} compounds, {"two states" if rec_b is not None else "one state"}, '
          f'{a.exhaustiveness} search, {jobs} worker{"s" if jobs > 1 else ""}, '
          f'{screen.nbytes / 1e6:.0f} MB of grids')
    done = [0]

    def progress(n, total, row):
        done[0] = n
        tag = '' if row.get('selectivity') is None else f'  selectivity {row["selectivity"]:+6.2f}'
        print(f'  [{n:5d}/{total}] {str(row.get("name"))[:28]:28s} '
              f'A {_fmt(row.get("score_a"))}  B {_fmt(row.get("score_b"))}{tag}'
              f'{"  " + row["error"] if row.get("error") else ""}')

    rows = SC.run(screen, compounds, jobs=jobs, keep_poses=a.keep_poses, progress=progress)
    s = SC.summarise(rows, top=a.top)
    print(f'\n{s["compounds"]} compounds, {s["scored"]} scored, {s["failed"]} could not be placed, '
          f'{s["seconds"] / 60:.1f} min of docking')
    if 'selectivity_median' in s:
        print(f'  selectivity: median {s["selectivity_median"]:+.2f}, '
              f'from {s["selectivity_min"]:+.2f} to {s["selectivity_max"]:+.2f}')
    print(f'  the {len(s["top"])} best:')
    for i, r in enumerate(s['top']):
        print(f'   {i + 1:3d}. {str(r["name"])[:30]:30s} A {_fmt(r["score_a"])}  B {_fmt(r["score_b"])}  '
              f'selectivity {_fmt(r["selectivity"])}  strain {r["strain_a"]:.2f}')
    if a.out:
        from pathlib import Path
        out = Path(a.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps({'states': {'a': site_a.as_dict(),
                                              'b': None if site_b is None else site_b.as_dict()},
                                   'parameters': {'exhaustiveness': a.exhaustiveness, 'seed': a.seed,
                                                  'poses': a.poses, 'library': a.library},
                                   'summary': {k: v for k, v in s.items() if k != 'top'},
                                   'rows': sorted(rows, key=SC.sort_key)}, indent=1), encoding='utf-8')
        print(f'written to {out}')
    print('\nSelectivity ranks compounds; it is not an affinity, not kcal/mol, and says nothing about\n'
          'whether a compound will block the transition. See docs/SCREENING_STATUS.md for what is measured.')
    return 0


def _fmt(x):
    return '    -' if x is None else f'{x:6.2f}'


def main(argv=None):
    ap = argparse.ArgumentParser(prog='rnafold3d', description='Physics-inspired RNA 3D ensemble prediction (v2 engine)')
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('predict', help='predict an all-atom conformer ensemble from sequence')
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--fasta')
    src.add_argument('--sequence')
    p.add_argument('--name', default='query')
    p.add_argument('--dbn', help='optional dot-bracket file (otherwise ViennaRNA predicts 2D)')
    p.add_argument('--structure', help='optional dot-bracket string')
    p.add_argument('--models', type=int, default=5)
    p.add_argument('--trajectories', type=int, default=0)
    p.add_argument('--max-structures', type=int, default=3)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--steps', type=int, default=0, help='annealing steps per trajectory (0 = automatic)')
    p.add_argument('--temperature', type=float, default=37.0)
    p.add_argument('--cluster-rmsd', type=float, default=0.0)
    p.add_argument('--workers', type=int, default=max(1, min(8, (os.cpu_count() or 2) - 1)))
    p.add_argument('--out', required=True)
    p.add_argument('--quiet', action='store_true')
    p.add_argument('--job-json', help='JSON with guided-exploration options (seed_structures, pull_restraints, relax_steps)')
    p.add_argument('--templates', choices=('auto', 'off'), default='auto',
                   help='use related experimental structures from the built-in library as templates (default auto)')
    p.add_argument('--zrna', choices=('off', 'auto'), default='off',
                   help='auto: add a hypothesis with a left-handed Z-RNA helix segment when its estimated A->Z free '
                        'energy is low enough (zrna.py; extra trajectories)')
    p.add_argument('--zrna-salt', type=float, default=0.15, metavar='M', help='Na+ (mol/L) for the Z-RNA estimate')
    p.add_argument('--zrna-binder', action='store_true', help='a Z-binding protein (ADAR1 Zalpha, ZBP1) is present')
    p.add_argument('--template-cutoff', default='', metavar='YYYY-MM-DD',
                   help='only use templates released before this date (blind benchmarks)')
    p.add_argument('--template-exclude', default='', metavar='PDB,PDB', help='PDB ids never used as templates')
    p.add_argument('--family', choices=('auto', 'profiles', 'infernal', 'off'), default=PredictConfig.family,
                   help='templates of remote relatives through the RNA family. profiles (default): the family '
                        'profiles that come with RCV, used where the built-in search finds no template; infernal: '
                        'the covariance models of Rfam (needs Infernal and Rfam.cm on this computer, see '
                        'rnafold3d/family.py), also beside a remote template; auto: both; off: no family step')
    p.add_argument('--template-model', action='append', metavar='FILE',
                   help='a 3D model of this sequence from another program (PDB or mmCIF; a deep-learning '
                        'prediction, a homology model) used as a template: its base pairs, distances and '
                        'torsions guide the search. Repeat the option for several models')
    p.add_argument('--pseudoknots', choices=('contacts', 'auto', 'off'), default=PredictConfig.pseudoknots,
                   help='also try a 2D with one crossing helix when it is more stable than the nested MFE: "contacts" asks '
                        'only that its paired nucleotides are near each other, "auto" asks for base-pair geometry '
                        '(default %(default)s)')
    p.add_argument('--fragments', choices=('auto', 'off'), default='auto',
                   help='graft hairpin-loop and junction fragments of library structures with a matching sequence (default auto)')
    p.add_argument('--domains', choices=('auto', 'off'), default='off',
                   help='experimental: chains of 240 nt or more fold their domains separately, then assemble them (default off)')
    p.add_argument('--shape', metavar='FILE', help='chemical-probing reactivities (SHAPE, DMS ...): one value per line or '
                   '"position value" lines; they guide the 2D hypotheses as pseudo-energies')
    p.add_argument('--alignment', metavar='FILE', help='aligned homologous sequences (FASTA with gaps, Stockholm or Clustal) '
                   'that contain the query: the covariation-supported consensus 2D becomes the first hypothesis')
    p.add_argument('--modifications', default='', metavar='POS:CODE,...',
                   help='modified nucleotides, e.g. "4:m6A,12:Y,20:I" (also written in the sequence: GGC[m6A]CU); '
                        'list them with "rnafold3d modifications"')
    p.set_defaults(func=_predict)
    mo = sub.add_parser('modifications', help='list the modified nucleotides RCV knows (code, name, effect on pairing)')
    mo.add_argument('--json', action='store_true')
    mo.set_defaults(func=_modifications)
    v = sub.add_parser('validate', help='independent all-atom validation of PDB/mmCIF files')
    v.add_argument('files', nargs='+')
    v.add_argument('--chain')
    v.set_defaults(func=_validate)
    s = sub.add_parser('ss', help='secondary-structure hypotheses from sequence (ViennaRNA)')
    g = s.add_mutually_exclusive_group(required=True)
    g.add_argument('--fasta')
    g.add_argument('--sequence')
    s.add_argument('--name', default='query')
    s.add_argument('--max-structures', type=int, default=3)
    s.add_argument('--temperature', type=float, default=37.0)
    s.set_defaults(func=_ss)
    im = sub.add_parser('import', help='package external PDB/mmCIF conformers as an ensemble (viewer contract)')
    im.add_argument('files', nargs='+')
    im.add_argument('--out', required=True)
    im.add_argument('--name', default='imported')
    im.add_argument('--chain')
    im.set_defaults(func=_import)
    vw = sub.add_parser('view', help='open the RCV application (same as the rcv command)')
    vw.add_argument('paths', nargs='*', help='ensemble package folders, PDB/mmCIF files or folders of them '
                                             '(structure files given together become one ensemble)')
    vw.add_argument('--port', type=int, default=8765)
    vw.add_argument('--no-browser', action='store_true', help='only print the URL')
    vw.add_argument('--browser-tab', action='store_true', help='open in a normal browser tab instead of an app window')
    vw.add_argument('--demo', action='store_true', help='also load the demo ensembles')
    vw.add_argument('--runs-dir', help='where predictions started from the GUI are written (default ./runs)')
    vw.add_argument('--chain', help='RNA chain to show when files contain several')
    vw.add_argument('--verbose', action='store_true')
    vw.set_defaults(func=_view)
    pk = sub.add_parser('pockets', help='pockets of a structure: where a compound could bind')
    pk.add_argument('structure', help='PDB file of the RNA')
    pk.add_argument('--chain')
    pk.add_argument('--top', type=int, default=10)
    pk.add_argument('--burial-min', type=int, default=5, choices=(4, 5, 6, 7),
                    help='of seven directions, how enclosed a site must be (5 = the sites known RNA '
                         'binders use, 6 = only deep pockets; see benchmark/screening/pocket_sites.py)')
    pk.add_argument('--json', help='write the pockets as JSON')
    pk.add_argument('--out-map', help='write the pocket points as a PDB of pseudo-atoms, to look at in RCV')
    pk.set_defaults(func=_pockets)
    dk = sub.add_parser('dock', help='dock compounds into a pocket (experimental: no affinity is predicted)')
    dk.add_argument('--receptor', required=True, help='PDB file of the RNA')
    dk.add_argument('--ligand', help='compounds to dock (SDF, MOL, MOL2, PDB); without it, the compounds in '
                                     'the receptor file are redocked')
    dk.add_argument('--chain')
    dk.add_argument('--pocket', type=int, default=1, help='which pocket of the structure (default the best)')
    dk.add_argument('--centre', help='x,y,z of the docking box instead of a pocket')
    dk.add_argument('--size', type=float, default=22.0, help='edge of the box when --centre is given')
    dk.add_argument('--site-of', metavar='RES', help='dock into the site of a compound already in the file '
                                                     '(a redocking test)')
    dk.add_argument('--pad', type=float, default=6.0, help='Å around the pocket or reference compound')
    dk.add_argument('--exhaustiveness', default='standard', choices=('quick', 'standard', 'thorough'))
    dk.add_argument('--seed', type=int, default=1)
    dk.add_argument('--poses', type=int, default=5)
    dk.add_argument('--limit', type=int, default=1000, help='at most this many compounds from the file')
    dk.add_argument('--from-complex', action='store_true', default=True,
                    help='read compounds in the receptor file as compounds, not as part of the RNA')
    dk.add_argument('--out', help='write the poses as an SDF')
    dk.set_defaults(func=_dock)
    sn = sub.add_parser('screen', help='screen a compound library against one or two conformations '
                                       '(experimental: a ranking, not an affinity)')
    sn.add_argument('--state-a', required=True, help='PDB file of conformation A')
    sn.add_argument('--state-b', help='PDB file of conformation B; without it, a one-state ranking')
    sn.add_argument('--library', required=True, help='compounds to screen (SDF, MOL, MOL2)')
    sn.add_argument('--chain')
    sn.add_argument('--pocket', type=int, default=1, help='which pocket of the structure (default the best)')
    sn.add_argument('--centre', help='x,y,z of the docking box instead of a pocket')
    sn.add_argument('--size', type=float, default=22.0, help='edge of the box when --centre is given')
    sn.add_argument('--site-of', metavar='RES', help='the site of a compound already in the file')
    sn.add_argument('--pad', type=float, default=6.0, help='Å around the pocket')
    sn.add_argument('--same-site', action='store_true', default=True,
                    help='measure state B at the nucleotides that line the site in state A (the default: '
                         'what a two-state screen asks is what happens to this site, and a pocket that has '
                         'closed in B has no pocket to match)')
    sn.add_argument('--own-pocket', dest='same_site', action='store_false',
                    help='instead, use the pocket ranking of state B in its own right')
    sn.add_argument('--burial-min', type=int, default=5, choices=(4, 5, 6, 7))
    sn.add_argument('--exhaustiveness', default='quick', choices=('quick', 'standard', 'thorough'))
    sn.add_argument('--seed', type=int, default=1)
    sn.add_argument('--poses', type=int, default=3)
    sn.add_argument('--keep-poses', type=int, default=0, help='keep the coordinates of this many compounds')
    sn.add_argument('--jobs', type=int, default=0, help='worker processes (0 = every core)')
    sn.add_argument('--limit', type=int, default=200000)
    sn.add_argument('--top', type=int, default=20)
    sn.add_argument('--out', help='write the ranked table as JSON')
    sn.set_defaults(func=_screen)
    rp = sub.add_parser('rnpdock', help='dock a protein onto an RNA, stems rigid and loops flexible '
                                        '(experimental: no affinity is predicted)')
    rp.add_argument('--rna', required=True, help='the RNA: a PDB/mmCIF structure or an .rcv ensemble')
    rp.add_argument('--protein', required=True, help='the protein structure (PDB or mmCIF)')
    rp.add_argument('--rna-chain', dest='rna_chain', help='which RNA chain of the file (default: the longest)')
    rp.add_argument('--protein-chains', dest='protein_chains', help='comma-separated protein chains to dock')
    rp.add_argument('--conformation', type=int, default=0,
                    help='only this conformation of an ensemble (1-based); 0 = every conformation')
    rp.add_argument('--exhaustiveness', choices=('quick', 'standard', 'thorough'), default='standard')
    rp.add_argument('--poses', type=int, default=10, help='poses kept per conformation')
    rp.add_argument('--site', help='restrain the search to poses that touch these nucleotides (e.g. 5-12,20)')
    rp.add_argument('--motif', help='an IUPAC motif of the expected site, for the mapping score')
    rp.add_argument('--rigid-loops', action='store_true', dest='rigid_loops',
                    help='do not re-sample the loops after docking')
    rp.add_argument('--hard-loops', action='store_true', dest='hard_loops',
                    help='treat loops as rigid as helices during the search')
    rp.add_argument('--cores', type=int, default=0, help='worker processes (default: half the cores)')
    rp.add_argument('--seed', type=int, default=20260101)
    rp.add_argument('--out', help='write the full result as JSON')
    rp.add_argument('--out-pdb', dest='out_pdb', help='write the best complex as a PDB file')
    rp.set_defaults(func=_rnpdock)
    ev = sub.add_parser('export-view', help='write the viewer document (JSON) for an ensemble, e.g. for sessions')
    ev.add_argument('paths', nargs='+')
    ev.add_argument('--out', required=True, help="output JSON file ('-' for stdout)")
    ev.add_argument('--chain')
    ev.add_argument('--name')
    ev.set_defaults(func=_export_view)
    a = ap.parse_args(argv)
    try:
        if a.cmd in ('validate', 'import'):
            a.files = expand_files(a.files)
        return a.func(a)
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f'rnafold3d {a.cmd}: error: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
