"""RCV 0.7.8: RNA-protein docking (rnafold3d.rnp), the reliability index, and the tab bar.

Nothing here needs the network: the protein is a small helix built in this file, and the RNA comes from the
demo ensemble that ships with RCV.
"""
import json
import math
import re
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / 'examples' / 'viewer_demo'
STATIC = ROOT / 'src' / 'rcv' / 'static'

try:
    import RNA  # noqa: F401
    HAVE_VIENNA = True
except ImportError:
    HAVE_VIENNA = False


# --------------------------------------------------------------------------------- a small protein
def helix_pdb(n=16, residue='ARG', chain='A'):
    """An ideal alpha helix of `n` residues as PDB text (N, CA, C, O and a short side chain).

    Not a real structure: enough atoms, in the right shapes, for the typing and the score to work on.
    """
    lines, serial = [], 1
    rise, turn, radius = 1.5, math.radians(100.0), 2.3
    for i in range(n):
        a = i * turn
        ca = np.array([radius * math.cos(a), radius * math.sin(a), i * rise])
        out = np.array([math.cos(a), math.sin(a), 0.0])
        atoms = {'N': ca + np.array([-0.6, -0.9, -0.5]), 'CA': ca,
                 'C': ca + np.array([0.9, 0.6, 0.5]), 'O': ca + np.array([1.4, 1.4, 1.1]),
                 'CB': ca + out * 1.5}
        if residue == 'ARG':
            atoms.update({'CG': ca + out * 2.9, 'CD': ca + out * 4.2, 'NE': ca + out * 5.4,
                          'CZ': ca + out * 6.6, 'NH1': ca + out * 7.6 + np.array([0, 0, 0.9]),
                          'NH2': ca + out * 7.6 - np.array([0, 0, 0.9])})
        elif residue == 'PHE':
            atoms.update({'CG': ca + out * 2.9, 'CD1': ca + out * 3.6 + np.array([0, 0, 1.2]),
                          'CD2': ca + out * 3.6 - np.array([0, 0, 1.2]),
                          'CE1': ca + out * 5.0 + np.array([0, 0, 1.2]),
                          'CE2': ca + out * 5.0 - np.array([0, 0, 1.2]), 'CZ': ca + out * 5.7})
        for name, xyz in atoms.items():
            el = name[0]
            lines.append(f'ATOM  {serial:5d}  {name:<3s} {residue:>3s} {chain}{i + 1:4d}    '
                         f'{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {el:>2s}')
            serial += 1
    lines.append('TER')
    lines.append('END')
    return '\n'.join(lines) + '\n'


def demo_target(k=0):
    from rcv.data import load_document
    from rcv.rcvfile import doc_coords
    from rnafold3d.rnp.rnaside import RnaTarget
    doc = load_document([DEMO / 'HIV1_TAR_prediction'])
    return RnaTarget.from_document(doc, doc_coords(doc), k), doc


class TestProtein(unittest.TestCase):
    def test_read_and_type(self):
        from rnafold3d.rnp import protein as PR
        prot = PR.read_protein(text=helix_pdb(12), name='helix')
        self.assertEqual(prot.n_residues, 12)
        self.assertEqual(prot.sequence(), 'R' * 12)
        s = prot.summary()
        self.assertEqual(s['basic_residues'], 12)
        self.assertAlmostEqual(s['net_charge'], 12.0, places=1)       # one plus per arginine
        self.assertEqual(len(prot.ring_centre), 12)                   # the guanidinium stacks like a ring
        nz = [i for i, n in enumerate(prot.name_of) if n == 'NH1']
        self.assertTrue(prot.donor[nz[0]])
        self.assertGreater(prot.charge[nz[0]], 0.0)

    def test_chains_and_selection(self):
        from rnafold3d.rnp import protein as PR
        text = helix_pdb(8, chain='A') + helix_pdb(6, 'PHE', chain='B')
        found = {c['chain']: c for c in PR.chains_in(text=text)}
        self.assertEqual(sorted(found), ['A', 'B'])
        self.assertEqual(found['B']['residues'], 6)
        only_b = PR.read_protein(text=text, chains=['B'])
        self.assertEqual(only_b.sequence(), 'F' * 6)
        self.assertAlmostEqual(only_b.summary()['net_charge'], 0.0, places=1)

    def test_moved_keeps_shape(self):
        from rnafold3d.rnp import protein as PR
        prot = PR.read_protein(text=helix_pdb(10))
        R = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float)
        moved = prot.moved(R, np.array([10.0, 0, 0]))
        d0 = np.linalg.norm(prot.xyz[0] - prot.xyz[-1])
        d1 = np.linalg.norm(moved.xyz[0] - moved.xyz[-1])
        self.assertAlmostEqual(d0, d1, places=6)
        self.assertAlmostEqual(float(np.linalg.norm(moved.centre() - prot.centre() - np.array([10.0, 0, 0]))), 0.0, places=6)


class TestStemLoopSplit(unittest.TestCase):
    def test_classify(self):
        from rnafold3d.rnp.rnaside import classify, segments_of
        #            0123456789
        pairs = [(0, 9), (1, 8), (2, 7)]
        elements, partner = classify(10, pairs)
        self.assertEqual(elements, ['stem', 'stem', 'stem', 'hairpin', 'hairpin', 'hairpin', 'hairpin',
                                    'stem', 'stem', 'stem'])
        self.assertEqual(partner[0], 9)
        segs = segments_of(elements)
        self.assertEqual([(s['kind'], s['start'], s['end']) for s in segs], [('hairpin', 3, 6)])

    def test_demo_ensemble(self):
        target, doc = demo_target()
        self.assertEqual(target.n, len(doc['sequence']))
        comp = target.composition()
        self.assertGreater(comp['stem'], 4)
        self.assertGreater(comp['flexible'], 2)
        self.assertEqual(len(target.atom_stem), len(target.receptor.xyz))
        # the three points of a nucleotide are where the contact potential expects them
        self.assertEqual(target.res_points.shape, (target.n, 3, 3))


class TestPotential(unittest.TestCase):
    def test_table_signs(self):
        from rnafold3d.rnp import potential as KB
        if not KB.available():
            self.skipTest('the contact table is not installed')
        t = KB.load()
        pot = t['potential']
        arg, phe, asp = KB.AMINO.index('ARG'), KB.AMINO.index('PHE'), KB.AMINO.index('ASP')
        g_phos = t['groups'].index('G:phosphate')
        a_base = t['groups'].index('A:base')
        self.assertLess(pot[arg, g_phos, 1], 0)            # arginine on the backbone: favourable
        self.assertLess(pot[phe, a_base, 0], 0)            # phenylalanine on a base face: favourable
        self.assertGreater(pot[asp, g_phos, 0], 0)         # aspartate against the backbone: not
        self.assertGreater(pot[phe, g_phos, 0], 0)
        info = KB.describe(t)
        self.assertTrue(info['available'])
        self.assertGreaterEqual(info['entries'], 100)


class TestScore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from rnafold3d.rnp import protein as PR
        cls.target, cls.doc = demo_target()
        cls.prot = PR.read_protein(text=helix_pdb(14), name='helix')

    def test_descriptors_and_split(self):
        from rnafold3d.rnp import dock as D, score as S
        centre = self.target.centre() + np.array([14.0, 0.0, 0.0])
        placed = D._place(self.prot, np.eye(3), centre)
        out = S.score(placed, self.target)
        for key in ('score', 'buried_area', 'contacts', 'hydrogen_bonds', 'salt_bridges',
                    'interface_nucleotides', 'stem_contacts', 'loop_contacts', 'single_stranded_share'):
            self.assertIn(key, out)
        self.assertEqual(out['stem_contacts'] + out['loop_contacts'], out['contact_pairs'])
        self.assertGreaterEqual(out['buried_area']['total'], 0.0)
        self.assertAlmostEqual(out['buried_area']['rna'],
                               out['buried_area']['rna_stem'] + out['buried_area']['rna_loop'], places=3)
        split = S.split_score(placed, self.target)
        self.assertIn('stem', split)
        self.assertIn('loop', split)

    def test_far_away_scores_zero(self):
        from rnafold3d.rnp import dock as D, score as S
        far = D._place(self.prot, np.eye(3), self.target.centre() + np.array([400.0, 0, 0]))
        out = S.score(far, self.target, descriptors=False)
        self.assertAlmostEqual(out['score'], 0.0, places=6)

    def test_overlap_is_punished_more_in_a_helix(self):
        """A protein pressed into a stem pays more than one pressed into a loop (the soft-core rule)."""
        from rnafold3d.rnp import score as S
        stem_atoms = np.nonzero(self.target.atom_stem)[0]
        loop_atoms = np.nonzero(~self.target.atom_stem)[0]
        if not len(stem_atoms) or not len(loop_atoms):
            self.skipTest('this conformation has no two kinds of nucleotide')
        soft = []
        for atoms in (stem_atoms, loop_atoms):
            prot = self.prot.moved(np.eye(3), self.target.receptor.xyz[atoms].mean(0) - self.prot.centre())
            raw, _ = S.pair_terms(prot, self.target, soft_loops=True)
            hard, _ = S.pair_terms(prot, self.target, soft_loops=False)
            soft.append((raw['repulsion'], hard['repulsion']))
        self.assertAlmostEqual(soft[0][0], soft[0][1], delta=max(1e-6, 0.3 * soft[0][1]))   # a stem pays in full
        self.assertLess(soft[1][0], soft[1][1] + 1e-9)                                      # a loop pays less


class TestFFT(unittest.TestCase):
    def test_rotations_are_rotations(self):
        from rnafold3d.rnp import fftdock
        R = fftdock.rotations(64)
        self.assertEqual(R.shape, (64, 3, 3))
        for M in R[::7]:
            self.assertTrue(np.allclose(M @ M.T, np.eye(3), atol=1e-8))
            self.assertAlmostEqual(float(np.linalg.det(M)), 1.0, places=8)
        self.assertTrue(np.allclose(R, fftdock.rotations(64)))          # deterministic

    def test_grid_score_matches_direct_sum(self):
        """What the FFT reports for a placement is what the grids say when multiplied point by point."""
        from rnafold3d.rnp import dock as D, fftdock, protein as PR
        target, _doc = demo_target()
        prot = PR.read_protein(text=helix_pdb(10))
        extent = 0.5 * float(np.linalg.norm(prot.xyz.max(0) - prot.xyz.min(0)))
        grid = fftdock.DockingGrid(target, protein_extent=extent, spacing=1.2)
        R = fftdock.rotations(8)[3]
        peaks = grid.scan_rotation(prot, R, keep=1)
        self.assertTrue(peaks)
        score, shift = peaks[0]
        placed = D._place(prot, R, grid.translation_of(shift))
        idx = np.round((placed.xyz - grid.origin) / grid.spacing).astype(int)
        ok = np.all((idx >= 0) & (idx < np.array(grid.shape)), axis=1)
        occ = np.zeros(grid.shape, np.float32)
        chg = np.zeros(grid.shape, np.float32)
        for a in np.nonzero(ok)[0]:
            i, j, k = idx[a]
            occ[i, j, k] = 1.0
            chg[i, j, k] += placed.charge[a]
        direct = -(float((grid.shape_grid * occ).sum())
                   - fftdock.ELEC_WEIGHT * float((grid.elec_grid * chg).sum()))
        self.assertAlmostEqual(score, direct, delta=1.0)

    def test_loops_are_softer_than_stems_on_the_grid(self):
        from rnafold3d.rnp import fftdock
        target, _doc = demo_target()
        grid = fftdock.DockingGrid(target, protein_extent=8.0, spacing=1.2)
        inside = grid.shape_grid[grid.shape_grid < 0]
        self.assertTrue((inside <= fftdock.LOOP_PENALTY + 1e-6).all())
        self.assertAlmostEqual(float(inside.min()), fftdock.CORE_PENALTY, places=4)


class TestFlexibleLoops(unittest.TestCase):
    def test_phosphate_and_loop_junction_geometry(self):
        from rcv.data import load_document
        from rcv.rcvfile import doc_coords
        from rnafold3d.rnp.flexloop import Mover, close_loop
        from rnafold3d.rnp.rnaside import RnaTarget

        doc = load_document([DEMO / '1EHZ_tRNA_prediction'])
        target = RnaTarget.from_document(doc, doc_coords(doc))
        segment = next(s for s in target.segments if s['start'] > 0 and s['end'] < target.n - 1
                       and len(s['residues']) >= 3)
        mover = Mover(target, segment)
        rec = target.receptor
        local = {name: i for i, name in enumerate(rec.name) if rec.residue[i] == segment['start']}
        phosphate = [local[name] for name in ('P', 'OP1', 'OP2', "O5'")]
        angles = np.zeros(len(mover.torsions))
        angles[0] = math.radians(15)
        moved = mover.apply(target.xyz, angles)

        def distances(xyz):
            points = xyz[phosphate]
            return np.linalg.norm(points[:, None, :] - points, axis=2)

        np.testing.assert_allclose(distances(moved), distances(target.xyz), atol=1e-10, rtol=0)
        anchors = mover.closure_atoms()
        reference = target.xyz[anchors]
        immobile, initial_gap = close_loop(mover, moved, reference, anchors, frozen=range(len(angles)))
        np.testing.assert_array_equal(immobile, moved)
        self.assertGreater(initial_gap, 0.2)
        closed, gap = close_loop(mover, moved, reference, anchors, frozen=[0])
        self.assertLessEqual(gap, 0.01)
        self.assertLess(np.max(np.linalg.norm(closed[anchors] - reference, axis=1)), 0.05)
        # The proposed torsion remains frozen while other bonds close the loop.
        np.testing.assert_allclose(closed[local['OP1']], moved[local['OP1']], atol=1e-10, rtol=0)

    def test_a_move_keeps_the_stems_and_the_bonds(self):
        from rnafold3d.rnp.flexloop import Mover
        target, _doc = demo_target()
        segs = [s for s in target.segments if s['kind'] != 'exterior' and len(s['residues']) >= 3]
        if not segs:
            self.skipTest('this conformation has no internal flexible segment')
        mover = Mover(target, segs[0])
        self.assertTrue(mover.torsions)
        xyz = np.array(target.receptor.xyz, float)
        angles = np.zeros(len(mover.torsions))
        angles[0] = math.radians(20.0)
        moved = mover.apply(xyz, angles)
        stem_atoms = np.nonzero(target.atom_stem)[0]
        first_stem = stem_atoms[stem_atoms < min(segs[0]['residues']) * 1]      # atoms before the segment
        if len(first_stem):
            self.assertTrue(np.allclose(moved[first_stem], xyz[first_stem], atol=1e-9))
        # bond lengths inside the moved part do not change: a torsion is a rigid rotation
        res = np.asarray(target.receptor.residue, int)
        sel = np.isin(res, segs[0]['residues'])
        a = np.nonzero(sel)[0]
        if len(a) > 3:
            d0 = np.linalg.norm(xyz[a[0]] - xyz[a[1]])
            d1 = np.linalg.norm(moved[a[0]] - moved[a[1]])
            self.assertAlmostEqual(d0, d1, places=6)

    def test_closure_brings_the_anchor_back(self):
        from rnafold3d.rnp.flexloop import Mover, close_loop
        target, _doc = demo_target()
        segs = [s for s in target.segments if s['end'] + 1 < target.n and len(s['residues']) >= 3]
        if not segs:
            self.skipTest('no closable segment')
        mover = Mover(target, segs[0])
        anchors = mover.closure_atoms()
        if not len(anchors):
            self.skipTest('no anchor atoms')
        xyz = np.array(target.receptor.xyz, float)
        reference = xyz[anchors].copy()
        angles = np.zeros(len(mover.torsions))
        angles[0] = math.radians(12.0)
        broken = mover.apply(xyz, angles)
        gap_before = float(np.sqrt(((broken[anchors] - reference) ** 2).sum(axis=1).mean()))
        self.assertGreater(gap_before, 0.2)                 # the move really breaks the chain there
        closed, gap_after = close_loop(mover, broken, reference, anchors, frozen=[0])
        self.assertLess(gap_after, 0.6)                     # ... and the closure mends it
        self.assertLess(gap_after, gap_before)
        closed[anchors] = reference          # as the refinement does: the next residue is fixed again
        # the point of the whole thing: the loop has moved and the helices have not
        res = np.asarray(target.receptor.residue, int)
        loop_atoms = np.nonzero(np.isin(res, segs[0]['residues']))[0]
        stem_atoms = np.nonzero(target.atom_stem)[0]
        moved_loop = float(np.sqrt(((closed[loop_atoms] - xyz[loop_atoms]) ** 2).sum(axis=1)).mean())
        self.assertGreater(moved_loop, 0.05)
        self.assertLess(float(np.abs(closed[stem_atoms] - xyz[stem_atoms]).max()), 1e-6)


class TestReport(unittest.TestCase):
    def test_motif_and_mapping(self):
        from rnafold3d.rnp import report as RP
        seq = 'GGCAUUGCACGGUUUUCC'
        self.assertEqual(RP.motif_sites(seq, 'AUUGCAC'), [(3, 9)])
        self.assertEqual(RP.motif_sites(seq, 'UUUU'), [(12, 15)])
        self.assertTrue(RP.motif_sites(seq, 'NNN'))
        fp = np.zeros(len(seq))
        fp[3:10] = 1.0
        m = RP.mapping(fp, seq, motif='AUUGCAC')
        self.assertTrue(m['available'])
        self.assertAlmostEqual(m['mapping_score'], 1.0, places=6)
        m2 = RP.mapping(fp, seq, expected=[12, 13, 14, 15])
        self.assertAlmostEqual(m2['mapping_score'], 0.0, places=6)

    def test_footprint(self):
        from rnafold3d.rnp import report as RP
        poses = [{'interface_nucleotides': [1, 2, 3], 'cluster_size': 3},
                 {'interface_nucleotides': [2, 3, 9], 'cluster_size': 1}]
        fp = RP.footprint(poses, 10)
        self.assertAlmostEqual(fp[2], 1.0, places=6)
        self.assertAlmostEqual(fp[1], 0.75, places=6)
        self.assertAlmostEqual(fp[9], 0.25, places=6)

    @unittest.skipUnless(HAVE_VIENNA, 'ViennaRNA not installed')
    def test_opening_cost(self):
        from rnafold3d.rnp import report as RP
        seq = 'GGGGAAAACCCC'
        free = RP.opening_cost(seq, [])
        held = RP.opening_cost(seq, [0, 1, 2, 3])
        self.assertIsNotNone(held)
        self.assertGreaterEqual(held['cost'], free['cost'] - 1e-6)
        self.assertGreater(held['cost'], 0.0)              # opening a helix costs something


class TestDockingPipeline(unittest.TestCase):
    """A whole (small) run: it must finish, be deterministic, and report the two halves apart."""

    def test_run(self):
        from rnafold3d.rnp import dock as D, protein as PR
        target, _doc = demo_target()
        prot = PR.read_protein(text=helix_pdb(12), name='helix')
        cfg = D.DockConfig(exhaustiveness='quick', rotations=24, rescore=0, refine_count=4,
                           keep_poses=3, flexible_loops=False, spacing=1.5, workers=1)
        poses, info = D.dock_conformation(target, prot, config=cfg)
        self.assertTrue(poses)
        self.assertLessEqual(len(poses), 3)
        self.assertEqual(sorted(poses, key=lambda p: p['score'])[0]['score'], poses[0]['score'])
        self.assertIn('grid_shape', info)
        full, placed = D.full_result(prot, target, poses[0])
        self.assertIn('split', full)
        self.assertEqual(len(full['per_nucleotide']), target.n)
        again, _ = D.dock_conformation(target, prot, config=cfg)
        self.assertAlmostEqual(poses[0]['score'], again[0]['score'], places=6)

    def test_docking_reads_an_rcv_ensemble(self):
        import tempfile
        from rcv import rcvfile
        from rcv.data import load_document
        from rnafold3d.cli import _rna_targets

        doc = load_document([DEMO / '1EHZ_tRNA_prediction'])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'ensemble.rcv'
            rcvfile.write(path, doc)
            targets, loaded = _rna_targets(path)
            self.assertEqual(len(targets), len(doc['conformations']))
            selected, _ = _rna_targets(path, conformation=len(targets))
            self.assertEqual(len(selected), 1)
            np.testing.assert_array_equal(selected[0].xyz, rcvfile.doc_coords(loaded)[-1])

    def test_ensemble_picks_a_conformation(self):
        from rcv.data import load_document
        from rcv.rcvfile import doc_coords
        from rnafold3d.rnp import dock as D, protein as PR, report as RP
        from rnafold3d.rnp.rnaside import RnaTarget
        doc = load_document([DEMO / 'HIV1_TAR_prediction'])
        coords = doc_coords(doc)
        targets = [RnaTarget.from_document(doc, coords, k) for k in range(min(2, len(doc['conformations'])))]
        prot = PR.read_protein(text=helix_pdb(10))
        cfg = D.DockConfig(exhaustiveness='quick', rotations=16, refine_count=3, keep_poses=2,
                           flexible_loops=False, spacing=1.5, workers=1)
        res = D.dock_ensemble(targets, prot, config=cfg)
        self.assertEqual(len(res['conformations']), len(targets))
        self.assertIn(res['best_conformation'], range(len(targets)))
        table = RP.conformation_table(res)
        self.assertEqual(len(table['rows']), len(targets))
        stab = RP.stability(res, targets[res['best_conformation']], doc['sequence'])
        self.assertIn('verdict', stab)
        self.assertIn('flexible_share', stab)


class TestViewerLayer(unittest.TestCase):
    def test_protein_handle_and_job_checks(self):
        from rcv import rnpdock
        info = rnpdock.parse_protein(helix_pdb(10), name='helix.pdb')
        self.assertEqual(info['residues'], 10)
        self.assertIn('handle', info)
        self.assertEqual(rnpdock.protein_summary(info['handle'])['name'], 'helix.pdb')
        self.assertEqual(len(rnpdock.protein_of(info['handle'])), info['atoms'])
        with self.assertRaises(KeyError):
            rnpdock.protein_summary('nope')

    def test_complex_pdb_uses_the_selected_poses_rna(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        from rcv import rnpdock
        from rcv.data import load_document
        from rcv.rcvfile import doc_coords
        from rnafold3d.rnp.protein import read_protein
        from rnafold3d.rnp.rnaside import RnaTarget

        doc = load_document([DEMO / '1EHZ_tRNA_prediction'])
        target = RnaTarget.from_document(doc, doc_coords(doc))
        xyz = target.xyz.copy()
        xyz[~target.atom_stem, 0] += 0.5
        refined = target.with_coordinates(xyz)
        protein = read_protein(text=helix_pdb(4))
        pose = {'rotation': np.eye(3), 'centroid': protein.centre(), 'score': -1.0}
        result = {'best_conformation': 0, 'conformations': [{'poses': [pose, dict(pose, refined_target=refined)]}]}
        job = SimpleNamespace(_raw=result, _targets={2: target}, which=[2], params={'protein': 'handle'},
                              protein_info={'name': 'helix'})
        with patch.object(rnpdock, 'protein_of', return_value=protein):
            for i, expected in enumerate((target, refined)):
                lines = rnpdock.complex_pdb(job, i).splitlines()
                coords = [[float(line[j:j + 8]) for j in (30, 38, 46)]
                          for line in lines if line.startswith('ATOM') and line[21] == 'R']
                np.testing.assert_allclose(coords, expected.xyz, atol=0.00051, rtol=0)

    def test_csv_header(self):
        from rcv import rnpdock

        class Fake:
            poses = [{'rank': 1, 'conformation': 0, 'score': -3.0, 'cluster_size': 2,
                      'buried_area': {'total': 100.0, 'rna_stem': 40.0, 'rna_loop': 60.0},
                      'contacts': 20, 'stem_contacts': 5, 'loop_contacts': 15, 'hydrogen_bonds': 3,
                      'salt_bridges': 1, 'single_stranded_share': 0.75,
                      'split': {'stem': -1.0, 'loop': -2.0}, 'interface_nucleotides': [1, 2]}]
        text = rnpdock.to_csv(Fake())
        self.assertIn('rank,conformation,score', text)
        self.assertIn('-3.0', text)


class TestReliability(unittest.TestCase):
    def test_report_splits_stems_from_loops(self):
        from rcv.data import load_document
        from rcv.reliability import report
        from rcv.server import confidence_of
        doc = load_document([DEMO / 'HIV1_TAR_prediction'])
        r = report(doc, confidence_of)
        if not r['available']:
            self.skipTest('the confidence model is not installed')
        self.assertEqual(r['scale'], [0, 100])
        c = r['conformations'][0]
        self.assertEqual(len(c['per_residue']), len(doc['sequence']))
        self.assertTrue(0 <= c['overall'] <= 100)
        self.assertIn('stem', c['by_element'])
        self.assertEqual(sum(c['bands'].values()), len(doc['sequence']))
        self.assertGreater(c['stem'], c['flexible'])          # helices beat loops in a predicted RNA
        self.assertIn('helices', r['verdict'])

    def test_bands_and_scale(self):
        from rcv.reliability import ALPHAFOLD_BANDS, RCV_BANDS, band_of, bands_for
        self.assertEqual(bands_for('alphafold3'), ALPHAFOLD_BANDS)
        self.assertEqual(band_of(95, ALPHAFOLD_BANDS), 'very high')
        self.assertEqual(band_of(40, ALPHAFOLD_BANDS), 'very low')
        self.assertEqual(band_of(70, RCV_BANDS), 'medium')

    def test_front_end_uses_the_alphafold_colours(self):
        js = (STATIC / 'js' / 'confidence.js').read_text(encoding='utf-8')
        self.assertIn('#0053d6', js)
        self.assertIn('#ff7d45', js)
        self.assertIn('Reliability (predicted lDDT)', js)


class TestTabBar(unittest.TestCase):
    """0.7.8 bug fix: a tab name was cut off when the tabs did not fit the panel."""

    def test_tabs_wrap_instead_of_being_clipped(self):
        css = (STATIC / 'css' / 'app.css').read_text(encoding='utf-8')
        rule = re.search(r'^\.tabs \{[^}]*\}', css, re.M)
        self.assertIsNotNone(rule)
        self.assertIn('flex-wrap: wrap', rule.group(0))
        self.assertNotIn('overflow-x: auto', rule.group(0))
        self.assertNotIn('.tabs.overflow', css)              # the fade-out mask is gone with it
        js = (STATIC / 'js' / 'app.js').read_text(encoding='utf-8')
        self.assertNotIn("classList.toggle('overflow'", js)

    def test_the_docking_window_is_wired_in(self):
        app_js = (STATIC / 'js' / 'app.js').read_text(encoding='utf-8')
        tools_js = (STATIC / 'js' / 'tools.js').read_text(encoding='utf-8')
        self.assertIn('rnppage', app_js)
        self.assertIn('openRnpDock', app_js)
        self.assertIn('openRnpDock', tools_js)
        self.assertTrue((STATIC / 'js' / 'rnpdock.js').exists())


class TestServerEndpoints(unittest.TestCase):
    """The two new endpoints, through a real local server: the docking job and the reliability report."""

    @classmethod
    def setUpClass(cls):
        import http.client
        import shutil
        import tempfile
        import threading
        from rcv import server as srv
        cls.tmp = tempfile.mkdtemp()
        cls.state = srv.AppState(Path(cls.tmp) / 'runs', [DEMO], [Path(cls.tmp) / 'plugins'])
        cls.server = srv.AppServer(('127.0.0.1', 0), cls.state)
        cls.port = cls.server.server_address[1]
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()
        st, raw = cls._req('POST', '/api/open', {'paths': [str(DEMO / 'HIV1_TAR_prediction')]})
        assert st == 200, raw[:300]
        cls.doc_id = json.loads(raw)['id']
        cls._shutil = shutil

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls._shutil.rmtree(cls.tmp, ignore_errors=True)

    @classmethod
    def _req(cls, method, path, body=None, raw_body=None, headers=None):
        import http.client
        c = http.client.HTTPConnection('127.0.0.1', cls.port, timeout=600)
        h = {'Host': f'localhost:{cls.port}', 'X-Viewer-Token': cls.state.token,
             'Content-Type': 'application/json', **(headers or {})}
        payload = raw_body if raw_body is not None else (json.dumps(body).encode() if body is not None else None)
        c.request(method, path, body=payload, headers=h)
        r = c.getresponse()
        out = r.read()
        c.close()
        return r.status, out

    def test_reliability_report(self):
        st, raw = self._req('POST', '/api/reliability', {'document': self.doc_id})
        self.assertEqual(st, 200, raw[:300])
        r = json.loads(raw)
        if not r['available']:
            self.skipTest('the confidence model is not installed')
        c = r['conformations'][0]
        self.assertEqual(r['scale'], [0, 100])
        self.assertIn('stem', c['by_element'])
        self.assertTrue(0 <= c['overall'] <= 100)

    def test_docking_job(self):
        import time
        from urllib.parse import quote
        st, raw = self._req('POST', '/api/rnpdock/protein', raw_body=helix_pdb(12).encode(),
                            headers={'Content-Type': 'application/octet-stream', 'X-Name': quote('helix.pdb')})
        self.assertEqual(st, 200, raw[:300])
        prot = json.loads(raw)
        self.assertEqual(prot['residues'], 12)
        st, raw = self._req('POST', '/api/rnpdock', {
            'document': self.doc_id, 'protein': prot['handle'], 'conformations': [0],
            'exhaustiveness': 'quick', 'poses': 3, 'cores': 2, 'flexible_loops': False, 'motif': 'GGC'})
        self.assertEqual(st, 200, raw[:300])
        job = json.loads(raw)
        for _ in range(600):
            st, raw = self._req('GET', f'/api/rnpdock/{job["id"]}')
            info = json.loads(raw)
            if info['status'] in ('done', 'failed', 'cancelled'):
                break
            time.sleep(1)
        self.assertEqual(info['status'], 'done', info.get('error'))
        st, raw = self._req('GET', f'/api/rnpdock/{job["id"]}/results')
        self.assertEqual(st, 200, raw[:300])
        res = json.loads(raw)
        self.assertTrue(res['poses'])
        one = res['poses'][0]
        for key in ('score', 'buried_area', 'contacts', 'stem_contacts', 'loop_contacts', 'split'):
            self.assertIn(key, one)
        self.assertEqual(len(res['analysis']['footprint']), len(res['analysis']['elements']))
        self.assertIn('verdict', res['analysis']['stability'])
        st, raw = self._req('POST', f'/api/rnpdock/{job["id"]}/pose', {'index': 0})
        self.assertEqual(st, 200, raw[:300])
        pose = json.loads(raw)
        self.assertTrue(pose['chains'] and pose['chains'][0]['residues'])
        st, raw = self._req('GET', f'/api/rnpdock/{job["id"]}/csv')
        self.assertEqual(st, 200)
        self.assertIn(b'rank,conformation,score', raw)
        st, raw = self._req('GET', f'/api/rnpdock/{job["id"]}/pdb?pose=0')
        self.assertEqual(st, 200)
        self.assertIn(b'ATOM', raw)
        self.assertIn(b' R ', raw[:4000])                      # the RNA as chain R



if __name__ == '__main__':
    unittest.main()
