"""CASP17 (2026) RNA benchmark of the RCV engine (rnafold3d) against the groups of the assessment.

CASP17 published its per-model score tables and every group's models on 2026-11-30. The experimental
reference structures were not in the download area when this benchmark was written (2026-12-04:
`download_area/CASP17/targets/` is empty), so the targets fall into three classes:

  reference   the experimental structure is in the PDB (R2304-R2307, R2456): scored exactly as CASP does,
              and the official numbers of the other groups are reproduced with the same command (`verify`);
  proxy       no public reference, but the best model of the assessment is within TM-score PROXY_MIN of the
              experiment by the official table: RCV is scored against that model. How far this estimate
              is from the real score is measured on the other groups' models, whose real scores are known
              (`proxy` writes the calibration);
  waiting     neither: RCV's models are stored and scored as soon as CASP releases the reference
              (`fetch` looks for it every time).

  fetch     score tables, sequences, references (PDB, and the CASP archive when it exists), group models
  run       predict every target from its sequence alone (5 models, as in CASP)
  verify    re-score the comparison groups' models against the PDB references; compare with the official table
  proxy     build the stand-in references and their calibration
  evaluate  tables and report in results/
  paired    two RCV runs target by target, with a bootstrap interval of the mean difference

Usage (repository root; ViennaRNA and US-align installed):
  python benchmark/casp17/compare.py fetch --models
  python benchmark/casp17/compare.py run --workers 16            # -> runs_v078
  python benchmark/casp17/compare.py verify
  python benchmark/casp17/compare.py proxy
  python benchmark/casp17/compare.py evaluate

Fairness: RCV's template library and junction geometry are limited to structures released before
2026-04-27, the day the first CASP17 RNA target was issued. No MSA, no deep learning.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import io
import json
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))

BASE = 'https://predictioncenter.org/download_area/CASP17'
TARGETS = json.loads((HERE / 'targets.json').read_text())
CUTOFF = '2026-04-27'
PROXY_MIN = 0.85          # a model this close to the experiment (official TM-score) can stand in for it
# comparison groups (CASP17 group name -> label): the three Das lab servers, the best other server, the
# classical expert group, the Kaggle winner entered as a server and the stock Protenix baseline
GROUPS = {'DASLAB_AI_HHMI_SRV': 'Nucleo dynamic (Das lab, agentic)', 'DASLAB_HHMI_BASE': 'Nucleo frozen (Das lab)',
          'Yang-Server': 'Yang-Server (trRosettaRNA2 + AF3 + Boltz-2 + Protenix)',
          'KAGGLE2_AYPY_HHMI': 'Kaggle Part 2, 2nd place (AyPy)', 'DASLAB_HHMI_PROTENX1': 'Protenix v1 (stock)',
          'Vfold': 'Vfold (human group)'}
SHORT = {'DASLAB_AI_HHMI_SRV': 'Nucleo dynamic', 'DASLAB_HHMI_BASE': 'Nucleo frozen', 'Yang-Server': 'Yang-Server',
         'KAGGLE2_AYPY_HHMI': 'Kaggle AyPy', 'DASLAB_HHMI_PROTENX1': 'Protenix', 'Vfold': 'Vfold', 'rcv': 'RCV'}


def cache_dir(a):
    return Path(a.cache)


def usalign():
    exe = shutil.which('USalign')
    if not exe:
        sys.exit('US-align not found (conda install -c bioconda usalign)')
    return exe


def download(url, dest, quiet=False):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        if not quiet:
            print('  download', url)
        tmp = dest.with_suffix(dest.suffix + '.part')
        with urllib.request.urlopen(url, timeout=900) as r, open(tmp, 'wb') as f:
            shutil.copyfileobj(r, f)
        tmp.replace(dest)
    return dest


def selected(a):
    only = set(filter(None, a.only.split(',')))
    return [t for t in TARGETS if (not only or t['id'] in only) and t['length'] <= a.max_length]


def given_inputs(a, t):
    """PredictConfig fields from the folders of --alignments and --template-models for one target."""
    out = {}
    if getattr(a, 'alignments', ''):
        f = Path(a.alignments) / f"{t['id']}.json"
        if f.exists():
            out['template_alignments'] = tuple(json.loads(f.read_text()))
    if getattr(a, 'template_models', ''):
        files = sorted((Path(a.template_models) / t['id']).glob('*.pdb'))
        if files:
            out['template_models'] = tuple(str(f) for f in files)
    return out


# -------------------------------------------------------------------------------------------------- run
def cmd_run(a):
    from rnafold3d.predict import predict, PredictConfig
    runs = Path(a.runs)
    stop = None
    if a.until:
        h, m = map(int, a.until.split(':'))
        stop = datetime.datetime.now().replace(hour=h, minute=m, second=0, microsecond=0)
    for t in sorted(selected(a), key=lambda t: t['length']):
        out = runs / t['id']
        if (out / 'metadata' / 'manifest.json').exists() and not a.force:
            print('skip (done)', t['id'])
            continue
        if stop and datetime.datetime.now() >= stop:
            print(f"stop: {a.until} reached before {t['id']}")
            break
        if out.exists():
            shutil.rmtree(out)
        extra = {}                         # engine options under test, e.g. --set template_fit_attempts=1
        for kv in filter(None, a.set.split(',')):
            k, v = kv.split('=', 1)
            extra[k] = {'true': True, 'false': False}.get(v.lower(), int(v) if v.lstrip('-').isdigit() else v)
        cfg = PredictConfig(n_models=5, trajectories=a.trajectories, seed=a.seed, workers=a.workers,
                            templates=a.templates, template_cutoff=a.template_cutoff, motifs=a.motifs, **{**extra, **given_inputs(a, t)})
        print(f"== {t['id']} ({t['length']} nt) {datetime.datetime.now():%H:%M}", flush=True)
        try:
            predict(t['sequence'], out, name=t['id'], config=cfg, log=None)
        except Exception as e:            # one failed target must not end the series
            print('   FAILED', type(e).__name__, e, flush=True)
            continue
        man = json.loads((out / 'metadata' / 'manifest.json').read_text())
        print('   ', man['statistics'], flush=True)


# ------------------------------------------------------------------------------------------- references
def official_table(c):
    """{target: {group name: {model index: row}}} from the official CASP17 RNA monomer table."""
    out = {}
    with (c / 'rna_monomers.csv').open() as f:
        for r in csv.DictReader(f):
            try:
                row = {'tm': float(r['tm_score']), 'rmsd': float(r['global_rmsd']), 'gr': r['gr_code'],
                       'lddt': float(r['lddt_no_checks'] or 0), 'inf_wc': float(r['inf_wc'] or 0),
                       'clash': float(r['clashscore'] or 0), 'server': r['type'] == '1'}
            except ValueError:
                continue
            out.setdefault(r['target'], {}).setdefault(r['name'], {})[int(r['model'])] = row
    return out


def _align(a, b, min_block=8):
    """{index in a: index in b} over the common blocks of two sequences, in order. The cryo-EM entries of the
    designed targets hold the design inside a large scaffold RNA (design 5' part, scaffold, design 3' part), where
    the CASP target has a short loop: the blocks map the two parts and leave the scaffold and the loop out."""
    import difflib
    out = {}
    for blk in difflib.SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks():
        if blk.size >= min_block:
            out.update({blk.a + k: blk.b + k for k in range(blk.size)})
    return out


def pdb_reference(cif_path, t, dest):
    """Chain of a PDB entry with the target's sequence, written with the target's residue numbers (chain A).
    For a homo-oligomer the chain with the most observed residues is taken."""
    from rnafold3d.structure_io import read_mmcif, write_pdb
    chains, _meta = read_mmcif(cif_path)
    seq = t['sequence']
    best = None
    for ch in chains.values():
        aln = _align(ch.sequence, seq)                      # chain position -> target position
        if len(aln) < 0.8 * min(len(seq), len(ch.sequence)):
            continue
        atoms = {aln[r.index - 1]: r.atoms for r in ch.residues if (r.index - 1) in aln and "C3'" in r.atoms}
        if best is None or len(atoms) > len(best[0]):
            best = (atoms, ch.auth_asym_id)
    if best is None:
        raise ValueError(f"{cif_path.name}: no chain with the sequence of {t['id']}")
    atoms, chain = best
    lines = []
    serial = 1
    for k in sorted(atoms):
        for name, xyz in atoms[k].items():
            if name.startswith('H'):
                continue
            el = name[0]
            lines.append(f"ATOM  {serial:5d} {name:<4s} {seq[k]:>3s} A{k + 1:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                         f"  1.00  0.00          {el:>2s}")
            serial += 1
    dest.write_text('\n'.join(lines + ['END']) + '\n')
    return len(atoms), chain


def casp_reference_listing():
    """Files in the CASP17 targets folder (empty until the references are released)."""
    try:
        with urllib.request.urlopen(f'{BASE}/targets/', timeout=60) as r:
            page = r.read().decode('latin-1')
    except Exception as e:
        print('  the CASP targets folder could not be read:', e)
        return None
    return [h for h in re.findall(r'href="([^"?/][^"]*)"', page) if not h.endswith('/')]


def clean_reference(text, chain=None):
    """RNA chain of a CASP reference as plain ATOM records (chain A), as scored by CASP."""
    out = []
    for line in text.splitlines():
        if line.startswith(('ATOM', 'HETATM')) and line[17:20].strip() in ('A', 'C', 'G', 'U') \
                and (chain is None or line[21] == chain):
            if chain is None:
                chain = line[21]
            out.append('ATOM  ' + line[6:21] + 'A' + line[22:])
    return '\n'.join(out + ['END']) + '\n'


def cmd_fetch(a):
    c = cache_dir(a)
    for f in ('results/rna_monomers.csv', 'sequences/casp17.RM2.seq.txt'):
        try:
            download(f'{BASE}/{f}', c / Path(f).name)
        except Exception as e:
            print('  failed:', f, e)
    # 1. references released by CASP (none on 2026-12-04)
    listing = casp_reference_listing()
    casp_refs = c / 'references_casp'
    if listing:
        print('  CASP targets folder:', listing)
        for name in listing:
            if not re.search(r'rna|^R\d', name, flags=re.I):
                continue
            f = download(f'{BASE}/targets/{name}', c / 'targets' / name)
            casp_refs.mkdir(exist_ok=True)
            if name.endswith(('.tgz', '.tar.gz', '.tar')):
                with tarfile.open(f) as tf:
                    for m in tf.getmembers():
                        tid = Path(m.name).stem
                        hit = next((t for t in TARGETS if tid in (t['id'], t['id'] + 'v1')), None)
                        if hit and m.name.endswith('.pdb'):
                            (casp_refs / f"{hit['id']}.pdb").write_text(clean_reference(tf.extractfile(m).read().decode()))
            elif name.endswith('.pdb'):
                hit = next((t for t in TARGETS if Path(name).stem == t['id']), None)
                if hit:
                    (casp_refs / f"{hit['id']}.pdb").write_text(clean_reference(f.read_text()))
    elif listing is not None:
        print('  CASP has not released the reference structures yet (targets folder is empty)')
    # 2. references from the PDB
    refs = c / 'references'
    refs.mkdir(exist_ok=True)
    for t in TARGETS:
        if not t.get('pdb'):
            continue
        cif = download(f"https://files.rcsb.org/download/{t['pdb']}.cif", c / 'pdb' / f"{t['pdb']}.cif")
        n, chain = pdb_reference(cif, t, refs / f"{t['id']}.pdb")
        print(f"  {t['id']}: PDB {t['pdb']} chain {chain}, {n} of {t['length']} nucleotides observed")
    # 3. the groups' models
    if a.models:
        table = official_table(c)
        for t in selected(a):
            best = max((r['tm'] for g in table.get(t['id'], {}).values() for r in g.values()), default=0)
            if reference_of(c, t)[1] or best >= PROXY_MIN:
                try:
                    download(f"{BASE}/predictions/RNA/{t['id']}.tar.gz", c / 'predictions' / f"{t['id']}.tar.gz")
                except Exception as e:
                    print('  failed:', t['id'], e)
    print('ok:', c)


def reference_of(c, t):
    """(file, kind): kind 'casp' (released by CASP), 'pdb', 'proxy' (best model of the assessment) or ''."""
    for kind, folder in (('casp', 'references_casp'), ('pdb', 'references'), ('proxy', 'proxies')):
        f = c / folder / f"{t['id']}.pdb"
        if f.exists():
            return f, kind
    return None, ''


# --------------------------------------------------------------------------------------------- scoring
def score(model, reference):
    """(TM-score normalised by the reference, RMSD) with residue-index superposition on C3', as in CASP."""
    p = subprocess.run([usalign(), str(model), str(reference), '-mol', 'RNA', '-TMscore', '1', '-outfmt', '2'],
                       capture_output=True, text=True, check=True)
    row = [l for l in p.stdout.splitlines() if l and not l.startswith('#')][-1].split('\t')
    return float(row[3]), float(row[4])


def one_chain(text):
    """First RNA chain of a CASP model as chain A (homo-oligomer models hold several chains)."""
    out, chain = [], None
    for line in text.splitlines():
        if line.startswith(('ATOM', 'HETATM')):
            if chain is None:
                chain = line[21]
            if line[21] == chain:
                out.append(line[:21] + 'A' + line[22:])
        elif line.startswith('TER') and out:
            break
    return '\n'.join(out + ['END']) + '\n'


def group_models(c, t, groups, table, models=(1, 2, 3, 4, 5)):
    """{group name: {model index: PDB text}} from the archive of the target's submitted models."""
    tgz = c / 'predictions' / f"{t['id']}.tar.gz"
    if not tgz.exists():
        return {}
    out = {}
    with tarfile.open(tgz) as tf:
        names = set(tf.getnames())
        for g in groups:
            rows = table.get(t['id'], {}).get(g)
            if not rows:
                continue
            code = next(iter(rows.values()))['gr']
            for k in models:
                name = f"{t['id']}/{t['id']}TS{int(code):03d}_{k}"
                if name in names:
                    out.setdefault(g, {})[k] = one_chain(tf.extractfile(name).read().decode(errors='replace'))
    return out


def cmd_verify(a):
    """Official TM-score and RMSD of the comparison groups against this script's score on the PDB references."""
    c = cache_dir(a)
    table = official_table(c)
    tmp = c / 'verify_model.pdb'
    diffs = []
    for t in selected(a):
        ref, kind = reference_of(c, t)
        if kind not in ('pdb', 'casp'):
            continue
        for g, models in group_models(c, t, list(table.get(t['id'], {})) if a.all_groups else GROUPS, table, (1,)).items():
            tmp.write_text(models[1])
            try:
                tm, rmsd = score(tmp, ref)
            except Exception:
                continue
            off = table[t['id']][g][1]
            diffs.append((t['id'], g, tm, off['tm'], rmsd, off['rmsd']))
            if not a.all_groups:
                print(f"{t['id']:8s} {g:22s} TM {tm:.3f} (official {off['tm']:.3f})  RMSD {rmsd:.2f} (official {off['rmsd']:.2f})")
    if not diffs:
        print('no reference with downloaded models (fetch --models)')
        return None
    d = [abs(x[2] - x[3]) for x in diffs]
    by_t = {}
    for x in diffs:
        by_t.setdefault(x[0], []).append(abs(x[2] - x[3]))
    res = {'models': len(d), 'mean_abs_tm_difference': round(st.mean(d), 4), 'max_abs_tm_difference': round(max(d), 4),
           'per_target_mean_abs': {k: round(st.mean(v), 4) for k, v in by_t.items()}}
    print(json.dumps(res, indent=1))
    Path(a.results).mkdir(exist_ok=True)
    (Path(a.results) / 'verify.json').write_text(json.dumps(res, indent=1))
    return res


# ----------------------------------------------------------------------------------------------- proxy
def cmd_proxy(a):
    """Stand-in references: the model of the assessment with the highest official TM-score (>= PROXY_MIN), for
    targets without a public experimental structure. Calibration: every other group's model 1 scored against the
    stand-in, next to its official score against the experiment."""
    c = cache_dir(a)
    table = official_table(c)
    prox = c / 'proxies'
    prox.mkdir(exist_ok=True)
    tmp = c / 'verify_model.pdb'
    cal = {}
    for t in selected(a):
        ref, kind = reference_of(c, t)
        if kind in ('pdb', 'casp'):
            (prox / f"{t['id']}.pdb").unlink(missing_ok=True)
            continue
        rows = [(r['tm'], g, k) for g, ms in table.get(t['id'], {}).items() for k, r in ms.items()]
        if not rows or max(rows)[0] < PROXY_MIN:
            continue
        got = None
        for tm, g, k in sorted(rows, reverse=True)[:5]:        # the best model that is in the archive
            m = group_models(c, t, [g], table, (k,))
            if m:
                got = (tm, g, k, m[g][k])
                break
        if got is None:
            print(f"{t['id']}: models not downloaded (fetch --models)")
            continue
        tm, g, k, text = got
        (prox / f"{t['id']}.pdb").write_text(text)
        pairs = []
        for g2, models in group_models(c, t, [x for x in table[t['id']] if x != g], table, (1,)).items():
            tmp.write_text(models[1])
            try:
                pairs.append((score(tmp, prox / f"{t['id']}.pdb")[0], table[t['id']][g2][1]['tm']))
            except Exception:
                pass
        err = [p - o for p, o in pairs]
        cal[t['id']] = {'model': f'{g} model {k}', 'official_tm': tm, 'official_rmsd': table[t['id']][g][k]['rmsd'],
                        'official_lddt': table[t['id']][g][k]['lddt'], 'calibration_models': len(pairs),
                        'mean_error': round(st.mean(err), 4), 'mean_abs_error': round(st.mean(map(abs, err)), 4),
                        'max_abs_error': round(max(map(abs, err)), 4),
                        # the same for models in the range where RCV's are expected (official TM >= 0.45)
                        'mean_abs_error_good_models': round(st.mean([abs(p - o) for p, o in pairs if o >= 0.45] or [0]), 4)}
        print(t['id'], cal[t['id']])
    Path(a.results).mkdir(exist_ok=True)
    (Path(a.results) / 'proxy_calibration.json').write_text(json.dumps(cal, indent=1))
    return cal


# --------------------------------------------------------------------------------------------- evaluate
RCV_RUNS = {'rcv': 'RCV 0.7.8 (physics + templates)', 'rcv_prev': 'RCV 0.7.7'}


def inf_wc(ref, model):
    """Base-pair accuracy (INF-WC: canonical pairs of the model vs the reference), from rnafold3d.metrics."""
    from rnafold3d.metrics import compare
    try:
        return compare(ref, model).get('inf_wc')
    except Exception:
        return None


def _rcv_scores(run, t, ref):
    """({rank: (tm, rmsd)}, INF-WC of model 1, manifest); None if the run is missing."""
    man_p = run / t['id'] / 'metadata' / 'manifest.json'
    if not man_p.exists():
        return None
    man = json.loads(man_p.read_text())
    if not man['conformers']:
        return {}, None, man
    models = {conf['rank']: score(run / t['id'] / conf['files']['pdb'], ref) for conf in man['conformers']} if ref else {}
    return models, (inf_wc(ref, run / t['id'] / man['conformers'][0]['files']['pdb']) if ref else None), man


def _release_dates():
    try:
        from rnafold3d.templates import Library
        return {m['pdb'].upper(): m['release'] for m in Library().meta}
    except Exception:
        return {}


def _mean(xs, nd=3):
    xs = [float(x) for x in xs if x not in (None, '')]
    return round(st.mean(xs), nd) if xs else None


def cmd_evaluate(a):
    c = cache_dir(a)
    runs = {'rcv': Path(a.runs), 'rcv_prev': Path(a.runs_prev) if a.runs_prev else None}
    runs = {k: v for k, v in runs.items() if v is not None and v.exists()}
    table = official_table(c)
    released = _release_dates()
    cal_p = Path(a.results) / 'proxy_calibration.json'
    cal = json.loads(cal_p.read_text()) if cal_p.exists() else {}
    rows = []
    for t in selected(a):
        ref, kind = reference_of(c, t)
        got = {k: _rcv_scores(run, t, ref) for k, run in runs.items()}
        off = table.get(t['id'], {})
        top1 = [m[1]['tm'] for m in off.values() if 1 in m]
        srv1 = [m[1]['tm'] for m in off.values() if 1 in m and m[1]['server']]
        row = {'target': t['id'], 'length': t['length'], 'family': t['family'], 'origin': t['origin'],
               'category': t['category'], 'ligand': t['ligand'], 'stoichiometry': t['stoichiometry'],
               'reference': {'pdb': f"PDB {t['pdb']}", 'casp': 'CASP', 'proxy': 'best CASP17 model', '': ''}[kind],
               'reference_kind': kind or 'waiting', 'n_groups': len(top1),
               'casp_median_top1_tm': round(st.median(top1), 3) if top1 else None,
               'casp_median_server_top1_tm': round(st.median(srv1), 3) if srv1 else None,
               'casp_best_top1_tm': round(max(top1), 3) if top1 else None,
               'casp_best_tm': round(max(r['tm'] for m in off.values() for r in m.values()), 3) if off else None}
        if kind == 'proxy' and t['id'] in cal:
            row.update({'proxy_model': cal[t['id']]['model'], 'proxy_official_tm': cal[t['id']]['official_tm'],
                        'proxy_mean_abs_error': cal[t['id']]['mean_abs_error']})
        man = (got.get('rcv') or (None, None, None))[2]
        if man:
            tmpl = man['conformers'][0].get('template') if man['conformers'] else None
            row.update({'rcv_valid': man['statistics']['valid'], 'rcv_trajectories': man['statistics']['trajectories'],
                        'rcv_wall_time_s': man['statistics']['wall_time_s'], 'rcv_template': tmpl or '',
                        'rcv_template_released': ' '.join(released.get(x.split('_')[0].upper(), '?')
                                                          for x in tmpl.split('+')) if tmpl else ''})
        for key, v in got.items():
            models = v[0] if v else None
            if not models:
                continue
            top = models.get(1) or models[min(models)]
            row.update({f'{key}_top1_tm': round(top[0], 3), f'{key}_best5_tm': round(max(x[0] for x in models.values()), 3),
                        f'{key}_top1_rmsd': round(top[1], 2), f'{key}_best5_rmsd': round(min(x[1] for x in models.values()), 2)})
            if v[1] is not None:
                row[f'{key}_top1_infwc'] = round(v[1], 3)
        for g in GROUPS:                                   # official numbers of the comparison groups
            m = off.get(g)
            if m:
                top = m.get(1) or m[min(m)]
                row.update({f'{g}_top1_tm': top['tm'], f'{g}_best5_tm': max(r['tm'] for r in m.values()),
                            f'{g}_top1_rmsd': top['rmsd'], f'{g}_top1_infwc': top['inf_wc']})
        if row.get('rcv_top1_tm') is not None and top1:
            row['rcv_top1_beats_groups'] = round(sum(x < row['rcv_top1_tm'] for x in top1) / len(top1), 3)
            row['rcv_top1_beats_servers'] = round(sum(x < row['rcv_top1_tm'] for x in srv1) / len(srv1), 3)
        rows.append(row)
        print(f"{t['id']:8s} {t['length']:4d} {row['reference_kind']:9s} RCV {row.get('rcv_top1_tm')} / {row.get('rcv_best5_tm')}"
              f"  [{row.get('rcv_template') or 'no template'}]  0.7.7 {row.get('rcv_prev_top1_tm')}"
              f"  | Nucleo {row.get('DASLAB_AI_HHMI_SRV_top1_tm')}  Protenix {row.get('DASLAB_HHMI_PROTENX1_top1_tm')}"
              f"  median {row['casp_median_top1_tm']}")
    out = Path(a.results)
    out.mkdir(exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (out / 'per_target.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    summary = summarise(rows, [k for k in RCV_RUNS if k in runs], cal)
    vp = out / 'verify.json'
    summary['verify'] = json.loads(vp.read_text()) if vp.exists() else None
    (out / 'summary.json').write_text(json.dumps(summary, indent=1))
    (out / 'README.md').write_text(report(rows, summary))
    print(json.dumps({k: v for k, v in summary.items() if k in ('reference', 'proxy', 'scored')}, indent=1))


def summarise(rows, rcv_keys, cal):
    keys = list(rcv_keys) + list(GROUPS)
    s = {'targets': len(rows), 'cutoff': CUTOFF, 'proxy_min_tm': PROXY_MIN}
    sets = {'reference': [r for r in rows if r['reference_kind'] in ('pdb', 'casp') and r.get('rcv_top1_tm') is not None],
            'proxy': [r for r in rows if r['reference_kind'] == 'proxy' and r.get('rcv_top1_tm') is not None]}
    sets['scored'] = sets['reference'] + sets['proxy']
    for name, rs in sets.items():
        d = {'n': len(rs), 'targets': [r['target'] for r in rs], 'methods': {}}
        for k in keys:
            have = [r for r in rs if r.get(f'{k}_top1_tm') is not None]
            if not have:
                continue
            tm1 = [r[f'{k}_top1_tm'] for r in have]
            d['methods'][k] = {'label': RCV_RUNS.get(k) or GROUPS[k], 'n': len(have), 'mean_top1_tm': _mean(tm1),
                               'mean_best5_tm': _mean(r[f'{k}_best5_tm'] for r in have),
                               'median_top1_rmsd': round(st.median(r[f'{k}_top1_rmsd'] for r in have), 2),
                               'top1_tm_ge_0.45': sum(x >= 0.45 for x in tm1),
                               'mean_top1_inf_wc': _mean(r.get(f'{k}_top1_infwc') for r in have),
                               # the same targets for RCV, so that a group with fewer targets is compared like with like
                               'rcv_mean_top1_tm_same_targets': _mean(r['rcv_top1_tm'] for r in have)}
        d['casp_median_group_mean_top1_tm'] = _mean(r['casp_median_top1_tm'] for r in rs)
        d['casp_median_server_mean_top1_tm'] = _mean(r['casp_median_server_top1_tm'] for r in rs)
        d['casp_best_model1_mean_tm'] = _mean(r['casp_best_top1_tm'] for r in rs)
        d['rcv_mean_fraction_of_groups_beaten'] = _mean(r.get('rcv_top1_beats_groups') for r in rs)
        d['rcv_mean_fraction_of_servers_beaten'] = _mean(r.get('rcv_top1_beats_servers') for r in rs)
        d['rcv_targets_with_template'] = [r['target'] for r in rs if r.get('rcv_template')]
        if rs:
            times = [r['rcv_wall_time_s'] for r in rs]
            d['rcv_wall_time_s'] = {'median': round(st.median(times)), 'max': round(max(times))}
        s[name] = d
    s['waiting'] = [r['target'] for r in rows if r['reference_kind'] == 'waiting']
    s['proxy_calibration'] = {k: v for k, v in cal.items() if k in sets['proxy'] or any(r['target'] == k for r in sets['proxy'])}
    return s


def report(rows, s):
    g = lambda x, nd=3: '–' if x is None else f'{x:.{nd}f}'
    f2 = lambda r, k: '–' if r.get(f'{k}_top1_tm') is None else f"{r[f'{k}_top1_tm']:.2f} / {r[f'{k}_best5_tm']:.2f}"
    L = ['# CASP17 RNA benchmark: RCV 0.7.8 and the groups of the assessment', '',
         'Generated by `benchmark/casp17/compare.py evaluate`. Scores: US-align, residue-index superposition on C3′ '
         'atoms, TM-score normalised by the reference (the `tm_score` column of the official CASP17 table), RMSD in Å. '
         'The numbers of the CASP17 groups are the official ones (`rna_monomers.csv`, published 2026-11-30).', '',
         '## Which targets can be scored today', '',
         f"CASP17 has published the scores and every submitted model, but not yet the experimental structures "
         f"(its `targets/` folder was empty when this was run). Of the {s['targets']} single-chain RNA targets up to "
         f"400 nt:", '',
         f"* **{s['reference']['n']} have their experimental structure in the PDB** "
         f"({', '.join(s['reference']['targets'])}). RCV is scored against it exactly as CASP scored the groups"
         + (f": the same command reproduces the official TM-score of {s['verify']['models']} submitted models with a "
            f"mean difference of {s['verify']['mean_abs_tm_difference']:.3f} (largest {s['verify']['max_abs_tm_difference']:.3f})."
            if s.get('verify') else '.'),
         f"* **{s['proxy']['n']} are scored against a stand-in** ({', '.join(s['proxy']['targets'])}): the submitted "
         f"model with the highest official TM-score, which is at least {PROXY_MIN} for these targets. This is an "
         f"estimate, not a measurement; its error is measured below on models whose real score is known.",
         f"* **{len(s['waiting'])} wait for the reference** ({', '.join(s['waiting'])}): the best submitted model is "
         f"too far from the experiment to stand in for it. RCV's models for them are stored in the run folder and are "
         f"scored when `compare.py fetch` finds the references.", '']
    L += ['## How blind this is for RCV', '',
          'Templates and junction geometry are limited to structures released before ' + CUTOFF + ', the start of the '
          'CASP17 prediction season; all PDB entries of the targets came later. The engine changes of 0.7.8 (two '
          'fixes of models built on a template, `docs/NUCLEO.md` 5.6 and 5.7) were found on the evaluation set of '
          'Nucleo and decided on chains of the structure library; the CASP17 targets were not looked at for them. '
          'What 0.7.7 learnt from these targets stays true: the four designed RNAs with a PDB entry (R2304–R2307) '
          'were examined to see why RCV fails on them, and the glycine riboswitches (R2317, R2318) and the permuted '
          'intron (R2429) showed what was wrong with templates of relatives and with rearranged constructs, so their '
          'numbers are not a blind test of the changes of 0.7.7; CASP16, which was not looked at, is '
          '(`benchmark/casp16`). The column RCV 0.7.7 is the release of 5 December 2026. The targets for which RCV '
          'finds no template were not run again with 0.7.8: its fixes act on template trajectories only, and such '
          'a target gives the same models (checked file by file on the six such targets of CASP16); their folders '
          'in the run are those of 0.7.7.', '']
    for name, title in (('reference', 'Targets with the experimental structure'), ('proxy', 'Targets scored against a stand-in (estimate)')):
        d = s[name]
        if not d['n']:
            continue
        L += [f'## {title}', '',
              '| Method | Targets | Mean TM-score, model 1 | Mean TM-score, best of 5 | RCV model 1 on the same targets | Median RMSD model 1 (Å) | TM ≥ 0.45 (model 1) | Mean INF-WC, model 1 |',
              '|---|---|---|---|---|---|---|---|']
        for k, v in d['methods'].items():
            label = f"**{v['label']}**" if k == 'rcv' else v['label']
            L.append(f"| {label} | {v['n']} | {g(v['mean_top1_tm'])} | {g(v['mean_best5_tm'])} | "
                     f"{g(v['rcv_mean_top1_tm_same_targets'])} | {g(v['median_top1_rmsd'], 1)} | {v['top1_tm_ge_0.45']}/{v['n']} | "
                     f"{g(v['mean_top1_inf_wc'], 2)} |")
        L += ['', f"Median CASP17 group, model 1 (mean over these targets): {g(d['casp_median_group_mean_top1_tm'])}; median "
              f"server: {g(d['casp_median_server_mean_top1_tm'])}; best model 1 of any group per target: "
              f"{g(d['casp_best_model1_mean_tm'])}. RCV's model 1 scores higher than "
              f"{100 * (d['rcv_mean_fraction_of_groups_beaten'] or 0):.0f}% of all groups and "
              f"{100 * (d['rcv_mean_fraction_of_servers_beaten'] or 0):.0f}% of the servers, on average."
              + (' The group numbers in this table are their official scores against the experiment; only the RCV '
                 'numbers are estimates.' if name == 'proxy' else ''), '',
              '| Target | nt | Molecule | Origin | RCV 0.7.8 | Template (released) | RCV 0.7.7 | Nucleo dynamic | Nucleo frozen | Yang-Server | Protenix | Vfold | CASP17 median / best |',
              '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for r in rows:
            if r['target'] not in d['targets']:
                continue
            tp = f"{r['rcv_template']} ({r['rcv_template_released']})" if r.get('rcv_template') else '–'
            L.append(f"| {r['target']} | {r['length']} | {r['family']} | {r['origin']} | **{f2(r, 'rcv')}** | {tp} | "
                     f"{f2(r, 'rcv_prev')} | {f2(r, 'DASLAB_AI_HHMI_SRV')} | {f2(r, 'DASLAB_HHMI_BASE')} | {f2(r, 'Yang-Server')} | "
                     f"{f2(r, 'DASLAB_HHMI_PROTENX1')} | {f2(r, 'Vfold')} | {g(r['casp_median_top1_tm'], 2)} / {g(r['casp_best_top1_tm'], 2)} |")
        L.append('')
        if name == 'proxy':
            L += ['How good the stand-in is: every other group\'s model 1 was scored against it and compared with its '
                  'official score against the experiment.', '',
                  '| Target | Stand-in (official TM-score, RMSD) | Models compared | Mean error | Mean absolute error | For models with TM ≥ 0.45 | Largest error |',
                  '|---|---|---|---|---|---|---|']
            for k, v in s['proxy_calibration'].items():
                L.append(f"| {k} | {v['model']} ({v['official_tm']:.3f}, {v['official_rmsd']:.1f} Å) | {v['calibration_models']} | "
                         f"{v['mean_error']:+.3f} | {v['mean_abs_error']:.3f} | {v['mean_abs_error_good_models']:.3f} | {v['max_abs_error']:.3f} |")
            L.append('')
    w = [r for r in rows if r['reference_kind'] == 'waiting']
    if w:
        L += ['## Targets that wait for the reference (official scores of the field)', '',
              '| Target | nt | Molecule | Origin | Nucleo dynamic | Nucleo frozen | Yang-Server | Protenix | Vfold | CASP17 median / best | RCV template |',
              '|---|---|---|---|---|---|---|---|---|---|---|']
        for r in w:
            L.append(f"| {r['target']} | {r['length']} | {r['family']} | {r['origin']} | {f2(r, 'DASLAB_AI_HHMI_SRV')} | "
                     f"{f2(r, 'DASLAB_HHMI_BASE')} | {f2(r, 'Yang-Server')} | {f2(r, 'DASLAB_HHMI_PROTENX1')} | {f2(r, 'Vfold')} | "
                     f"{g(r['casp_median_top1_tm'], 2)} / {g(r['casp_best_top1_tm'], 2)} | {r.get('rcv_template') or '–'} |")
        L.append('')
    L += ['## Fairness notes', '',
          f'* The CASP17 groups predicted blind between April and August 2026. RCV was run afterwards; its template '
          f'library and junction geometry were limited to structures released before {CUTOFF}, the day the first '
          f'CASP17 RNA target was issued. The five PDB references were released on 2026-05-27 and 2026-08-19.',
          '* The reference of R2304–R2307 and R2456 is the designed or selected RNA as it was solved inside a large '
          'scaffold RNA by cryo-EM; the CASP target sequence has a short loop in place of the scaffold, and those loop '
          'nucleotides are not part of the reference (96–101 of 100–105 and 165 of 198 nucleotides are scored).',
          '* RCV settings: 5 models, 40 trajectories, seed 42. No MSA, no deep learning, no ligands, one chain '
          '(R2305, R2323 and R2457 are homodimers in the experiment).',
          '* What was changed in the engine after seeing CASP17 results is listed in the changelog; choices were made on '
          'the development benchmarks, and this table is reported whatever its outcome.',
          '* TM-score above about 0.45 usually means the global fold is right; below 0.3 the fold is essentially random.']
    return '\n'.join(L) + '\n'


def bootstrap_ci(diffs, n=20000, seed=1):
    import numpy as np
    d = np.asarray(diffs, float)
    rng = np.random.default_rng(seed)
    means = d[rng.integers(0, len(d), (n, len(d)))].mean(axis=1)
    return float(d.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def cmd_paired(a):
    """Two RCV runs on the same targets: model 1 and best of 5, mean difference with a 95% bootstrap interval."""
    c = cache_dir(a)
    A, B = Path(a.runs), Path(a.runs_prev)
    rows = []
    for t in selected(a):
        ref, kind = reference_of(c, t)
        if not ref:
            continue
        ra, rb = _rcv_scores(A, t, ref), _rcv_scores(B, t, ref)
        if not ra or not rb or not ra[0] or not rb[0]:
            continue
        ta, tb = [v[0] for _k, v in sorted(ra[0].items())], [v[0] for _k, v in sorted(rb[0].items())]
        rows.append({'target': t['id'], 'kind': kind, 'a1': ta[0], 'b1': tb[0], 'a5': max(ta), 'b5': max(tb),
                     'ta': ra[2]['conformers'][0].get('template') or '-', 'tb': rb[2]['conformers'][0].get('template') or '-'})
    print(f"{'target':9s} {'ref':6s} {A.name:>20s} {B.name:>20s}   model 1 / best of 5")
    for r in rows:
        print(f"{r['target']:9s} {r['kind']:6s} {r['a1']:.3f} / {r['a5']:.3f}  {r['b1']:.3f} / {r['b5']:.3f}   "
              f"{r['a1'] - r['b1']:+.3f} / {r['a5'] - r['b5']:+.3f}   {r['ta']} | {r['tb']}")
    out = {}
    for key, name in (('1', 'model 1'), ('5', 'best of 5')):
        if not rows:
            break
        m, lo, hi = bootstrap_ci([r['a' + key] - r['b' + key] for r in rows])
        out[name] = {'mean': _mean(r['a' + key] for r in rows), 'mean_prev': _mean(r['b' + key] for r in rows),
                     'difference': round(m, 4), 'ci95': [round(lo, 4), round(hi, 4)], 'targets': len(rows)}
        print(f"{name:10s} mean {out[name]['mean']:.3f} vs {out[name]['mean_prev']:.3f}: difference {m:+.3f} "
              f"(95% interval {lo:+.3f} to {hi:+.3f}, {len(rows)} targets)")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['fetch', 'run', 'evaluate', 'verify', 'proxy', 'paired'])
    ap.add_argument('--cache', default=str(HERE / 'cache'))
    ap.add_argument('--runs', default=str(HERE / 'runs_v078'), help='RCV run')
    ap.add_argument('--runs-prev', default=str(HERE / 'runs_v077'), help='evaluate, paired: the earlier RCV run')
    ap.add_argument('--models', action='store_true', help="fetch: also download the groups' models of the scored targets")
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--trajectories', type=int, default=40)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--only', default='')
    ap.add_argument('--max-length', type=int, default=10 ** 6, help='only targets up to this length')
    ap.add_argument('--until', default='', help='run: start no new target after HH:MM (local time)')
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--all-groups', action='store_true', help='verify: every group instead of the comparison groups')
    ap.add_argument('--results', default=str(HERE / 'results'), help='evaluate: output folder')
    ap.add_argument('--templates', choices=['auto', 'off'], default='auto')
    ap.add_argument('--template-cutoff', default=CUTOFF,
                    help='run: only templates released before this date (default: the first CASP17 RNA target)')
    ap.add_argument('--motifs', choices=['auto', 'off'], default='auto', help='run: junction geometry from the library')
    ap.add_argument('--set', default='', help='run: PredictConfig fields, key=value,... (controls for a comparison)')
    ap.add_argument('--alignments', default='', help='run: folder with <target>.json alignments to library chains made '
                    'by another aligner (benchmark/rfam_bridge.py), given to the engine as template_alignments')
    ap.add_argument('--template-models', default='', help='run: folder with <target>/*.pdb models of another '
                    'program, given to the engine as template models (extmodel.py)')
    a = ap.parse_args()
    globals()['cmd_' + a.command](a)


if __name__ == '__main__':
    main()
