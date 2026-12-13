"""Check false selectivity on identical RNA and ligand placements in a matched crystal pair.

Run from a checkout with its src on PYTHONPATH. Set --data-root when benchmarking a
different revision against the same input files. Outputs are JSON.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from rcv import screening
from rcv.data import load_document
from rcv.rcvfile import doc_coords
from rnafold3d.screening import chem
from rnafold3d.screening.receptor import Receptor
from rnafold3d.screening.screen import Screen

ROOT = Path(__file__).resolve().parents[2]
TARGETS = ('1F1T_A', '1Y26_A', '2GDI_A', '1EHZ_A')


def measure(root, target, seed, moved, search, spacing):
    doc = load_document([root / 'benchmark/data/samples' / target / 'reference.pdb'])
    xyz = np.asarray(doc_coords(doc), float)[0]
    rot = np.array([[0., -1., 0.], [0., 0., 1.], [-1., 0., 0.]])
    shift = np.array([17., -23., 11.])
    coords = np.stack([xyz, xyz @ rot.T + shift if moved else xyz])
    rec_a, rec_b = (Receptor.from_document(doc, coords, k) for k in (0, 1))
    site, info = screening.site_of(doc, coords, 0, {'mode': 'pocket', 'pocket': 1})
    other, _ = screening.matching_site(doc, coords, 1, site, info['residues'])
    expected = np.asarray(site.centre) @ rot.T + shift if moved else site.centre
    delta = np.linalg.norm(np.asarray(other.centre) - expected)
    screen = Screen(rec_a, site, rec_b, other, seed=seed,
                    exhaustiveness=search, spacing=spacing)
    library = chem.read_sdf(root / 'src/rcv/static/examples/demo-compounds.sdf')
    start = perf_counter()
    screen.prepare()
    grid_seconds = perf_counter() - start
    rows = []
    for i, mol in enumerate(library):
        result = screen.one(mol, i, keep_poses=True)
        if result.selectivity is None:
            raise RuntimeError(f'{target}/{mol.name}: {result.error or "missing pose"}')
        a, b = (np.asarray(result.poses[k]) for k in ('a', 'b'))
        reference_pose = a @ rot.T + shift if moved else a
        rows.append(dict(compound=mol.name, a=result.score_a, b=result.score_b,
                         difference=result.selectivity,
                         pose_rmsd=float(np.sqrt(np.mean(np.sum((b - reference_pose)**2, axis=1)))),
                         seconds=result.seconds))
    return dict(target=target, seed=seed, moved=moved, search=search, spacing=spacing,
                centre_error=float(delta), edge_a=site.size, edge_b=other.size,
                grid_seconds=grid_seconds, rows=rows)


def crystal_pair(root, seed):
    """Screen the two deposited ligands against chain A of 8D28 and 8D2B using the public CLI."""
    from contextlib import redirect_stdout
    import sys
    from tempfile import TemporaryDirectory

    from rnafold3d import cli
    from rnafold3d.screening import dock
    from rnafold3d.screening.receptor import read_complex
    from rnafold3d.structure_io import parse_cif

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        paths, ligands = [], []
        for entry, code in [('8D28', 'TEP'), ('8D2B', 'QAX')]:
            # The screening CLI reads PDB. Preserve the deposit's ATOM/HETATM split and author IDs.
            source = root / 'benchmark/data/raw' / f'{entry}.cif'
            atoms = parse_cif(source.read_text())['_atom_site']
            records = []
            for i, name in enumerate(atoms['label_atom_id']):
                chain = atoms['auth_asym_id'][i]
                element = atoms['type_symbol'][i]
                if chain != 'A' or atoms['label_alt_id'][i] not in ('.', '?', 'A') or element in ('H', 'D'):
                    continue
                number = int(atoms['auth_seq_id'][i])
                x, y, z = (float(atoms['Cartn_' + a][i]) for a in 'xyz')
                records.append(f"{atoms['group_PDB'][i]:6s}{i + 1:5d} {name:4s} {atoms['auth_comp_id'][i]:>3s} "
                               f"{chain}{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {element:>2s}")
            path = folder / f'{entry}.pdb'
            path.write_text('\n'.join(records) + '\n')
            paths.append(path)
            _, compounds = read_complex(path)
            ligands.append(next(m for m in compounds if m.properties['residue'] == code))
        library = folder / 'library.sdf'
        report = folder / 'screen.json'
        chem.write_sdf(ligands, path=library)
        with redirect_stdout(sys.stderr):
            cli.main(['screen', '--state-a', str(paths[0]), '--state-b', str(paths[1]),
                      '--site-of', 'TEP', '--library', str(library), '--seed', str(seed),
                      '--keep-poses', '2', '--jobs', '1', '--out', str(report)])
        rows = []
        for row in json.loads(report.read_text())['rows']:
            i = row['index']
            mol = ligands[i]
            native_error = dock.rmsd(row['poses']['ab'[i]], mol.xyz, mol.elements)
            rows.append(dict(compound=mol.name, selectivity=row['selectivity'], native_pose_rmsd=native_error))
        return dict(target='8D28_A/8D2B_A', seed=seed, search='quick', rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=ROOT)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--target', choices=TARGETS, help='null control on an automatic pocket')
    group.add_argument('--crystal-pair', action='store_true', help='quick search on 8D28 and 8D2B')
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--moved', action='store_true')
    parser.add_argument('--search', choices=('quick', 'standard'), default='quick')
    parser.add_argument('--spacing', type=float, default=0.375)
    args = parser.parse_args()
    if args.crystal_pair:
        if args.moved or args.search != 'quick' or args.spacing != 0.375:
            parser.error('--moved and alternate search or spacing apply only with --target')
        result = crystal_pair(args.data_root, args.seed)
    else:
        result = measure(args.data_root, args.target, args.seed, args.moved, args.search, args.spacing)
    print(json.dumps(result, indent=2))
