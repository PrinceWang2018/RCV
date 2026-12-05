"""0.7.7: templates whose parts follow in another order in the query (engine 2.6.0), the CASP17 benchmark helpers,
structure files opened by RCV from the file manager, base pairing as the default colour, the interface theme."""
import importlib.util
import json
import re
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from rnafold3d import templates as T          # noqa: E402
from rnafold3d.predict import PredictConfig   # noqa: E402

STATIC = ROOT / 'src' / 'rcv' / 'static'


def random_sequence(n, seed):
    rng = np.random.default_rng(seed)
    return ''.join('ACGU'[k] for k in rng.integers(0, 4, n))


class TestRearrangedBlocks(unittest.TestCase):
    """templates.rearranged_blocks: the same template in another order, on strong local evidence only."""

    def setUp(self):
        self.target = random_sequence(120, 3)
        self.query = self.target[70:] + 'AAAA' + self.target[:70]          # circular permutation with a linker

    def test_collinear_alignment_covers_one_part_only(self):
        _score, aln = T.align_segments(self.query, self.target)
        self.assertLessEqual(len(aln), 75)

    def test_second_part_is_added(self):
        _score, aln = T.align_segments(self.query, self.target)
        full, added = T.rearranged_blocks(self.query, self.target, aln)
        self.assertEqual(added, 1)
        self.assertGreaterEqual(len(full), 116)
        self.assertEqual(full, sorted(full))
        self.assertEqual(len({b for _, b in full}), len(full), 'a template residue is used once')
        self.assertTrue(all(self.query[a] == self.target[b] for a, b in full))
        # query 1-50 is template 71-120, query 55-124 is template 1-70
        m = dict(full)
        self.assertEqual(m[10], 80)
        self.assertEqual(m[60], 6)

    def test_weak_identity_is_refused(self):
        rng = np.random.default_rng(5)
        part = list(self.target[:70])
        for k in rng.choice(70, 16, replace=False):                        # 23% of the second part changed
            part[k] = 'ACGU'[('ACGU'.index(part[k]) + 1) % 4]
        query = self.target[70:] + 'AAAA' + ''.join(part)
        _score, aln = T.align_segments(query, self.target)
        full, added = T.rearranged_blocks(query, self.target, aln)
        self.assertEqual(added, 0)
        self.assertEqual(full, sorted(aln))

    def test_short_block_is_refused(self):
        query = self.target[20:] + 'AAAA' + self.target[:20]               # the moved part has 20 nt, below 25
        _score, aln = T.align_segments(query, self.target)
        _full, added = T.rearranged_blocks(query, self.target, aln)
        self.assertEqual(added, 0)

    def test_collinear_template_is_unchanged(self):
        _score, aln = T.align_segments(self.target, self.target)
        full, added = T.rearranged_blocks(self.target, self.target, aln)
        self.assertEqual((added, len(full)), (0, 120))

    def test_setting(self):
        self.assertTrue(PredictConfig().template_rearranged)


class TestHelixRegisters(unittest.TestCase):
    """templates.snap_helices: a template helix is moved to the register in which the query can pair."""
    #        0123 45678 9012 34567 8901
    TSEQ = 'AAAA' 'GGCGC' 'UUCG' 'GCGCC' 'AAAA'
    PAIRS = [(4, 17), (5, 16), (6, 15), (7, 14), (8, 13)]

    def test_template_helices(self):
        self.assertEqual(T.template_helices(self.PAIRS), [self.PAIRS])
        self.assertEqual(T.template_helices(self.PAIRS[:2]), [], 'two pairs are not a helix')
        split = T.template_helices(self.PAIRS + [(20, 40), (21, 39), (22, 38), (24, 36)], min_len=3)
        self.assertEqual(len(split), 2)

    def test_shifted_strand_is_moved_back(self):
        query = self.TSEQ[:13] + 'A' + self.TSEQ[13:]               # one nucleotide more in the loop
        # an alignment that puts the insertion after the helix: the 3' strand is one position off
        aln = [(k, k) for k in range(18)] + [(k + 1, k) for k in range(18, 22)]
        before = sum(query[dict((t, q) for q, t in aln)[a]] + query[dict((t, q) for q, t in aln)[b]] in T.SNAP_PAIR
                     for a, b in self.PAIRS)
        self.assertLess(before, 5)
        new, moved = T.snap_helices(query, self.TSEQ, self.PAIRS, aln)
        self.assertEqual(moved, 1)
        m = {t: q for q, t in new}
        for a, b in self.PAIRS:
            self.assertIn(query[m[a]] + query[m[b]], T.SNAP_PAIR)
        self.assertEqual([m[t] for t in range(13, 18)], [14, 15, 16, 17, 18])
        self.assertEqual(len({q for q, _ in new}), len(new))
        self.assertEqual(new, sorted(new))
        self.assertTrue(all(b2 > b1 for (_, b1), (_, b2) in zip(new, new[1:])), 'the alignment stays collinear')

    def test_a_correct_alignment_is_left_alone(self):
        aln = [(k, k) for k in range(len(self.TSEQ))]
        new, moved = T.snap_helices(self.TSEQ, self.TSEQ, self.PAIRS, aln)
        self.assertEqual((new, moved), (aln, 0))

    def test_a_helix_the_query_cannot_form_is_not_invented(self):
        query = 'AAAA' 'GGCGC' 'UUCG' 'AAAAA' 'AAAA'                # the 3' strand is gone in the query
        aln = [(k, k) for k in range(len(query))]
        new, moved = T.snap_helices(query, self.TSEQ, self.PAIRS, aln)
        self.assertEqual((new, moved), (aln, 0))

    def test_two_segments_of_a_structure_alignment(self):
        S = np.full((60, 70), -3, np.int64)
        for k in range(20):
            S[k, k] = 2                                              # first block
            S[35 + k, 48 + k] = 2                                    # second block, after a different linker
        score, one = T._sw_matrix(S)
        self.assertEqual(len(one), 20)
        _score, two = T._sw_segments(S, 24, 3)
        self.assertEqual(len(two), 40)
        self.assertEqual(two, sorted(two))


class TestHelixCompletion(unittest.TestCase):
    """templates.complete_helices: holes and ends of template helices."""
    #          0123 45678 9012 34567 8901
    QUERY = 'AAAA' 'GGCGC' 'UUCG' 'GCGCC' 'AAAA'

    @staticmethod
    def xyz(pairs_at, far=()):
        """Coordinates in which the listed residue pairs are 15 A apart (pairing distance) and others are not."""
        out = {}
        for k, (a, b) in enumerate(pairs_at):
            out[a] = np.array([0.0, 40.0 * k, 0.0])
            out[b] = np.array([15.0, 40.0 * k, 0.0])
        for k, (a, b) in enumerate(far):
            out[a] = np.array([200.0, 40.0 * k, 0.0])
            out[b] = np.array([240.0, 40.0 * k, 0.0])
        return out

    def test_a_hole_is_filled(self):
        got = T.complete_helices(self.QUERY, [(4, 17), (6, 15), (8, 13)], {})
        self.assertEqual(got, [(4, 17), (5, 16), (6, 15), (7, 14), (8, 13)])

    def test_an_end_is_extended_only_at_pairing_distance(self):
        self.assertEqual(T.complete_helices(self.QUERY, [(4, 17), (5, 16)], {}), [(4, 17), (5, 16)])
        near = self.xyz([(6, 15), (7, 14)])
        self.assertEqual(T.complete_helices(self.QUERY, [(4, 17), (5, 16)], near), [(4, 17), (5, 16), (6, 15), (7, 14)])
        far = self.xyz([], far=[(6, 15)])
        self.assertEqual(T.complete_helices(self.QUERY, [(4, 17), (5, 16)], far), [(4, 17), (5, 16)])

    def test_residues_that_cannot_pair_are_not_paired(self):
        query = self.QUERY[:6] + 'A' + self.QUERY[7:]                 # position 6 is A: A-G is no pair
        got = T.complete_helices(query, [(4, 17), (5, 16), (7, 14), (8, 13)], {})
        self.assertNotIn((6, 15), got)

    def test_a_hairpin_loop_keeps_three_nucleotides(self):
        got = T.complete_helices('GGGGCAAGCCCC', [(0, 11), (1, 10), (2, 9)], self.xyz([(3, 8), (4, 7)]))
        self.assertIn((3, 8), got)
        self.assertNotIn((4, 7), got)                                # 4 and 7 would leave a loop of two


@unittest.skipUnless(T.LIBRARY_FILE.exists(), 'template library not installed')
class TestTemplateOfARelative(unittest.TestCase):
    """hypothesis(release, complete) on a real pair of relatives: a tRNA and a tRNA of another species."""

    @classmethod
    def setUpClass(cls):
        cls.lib = T.load_library()
        ok = [k for k, m in enumerate(cls.lib.meta)
              if 74 <= m['length'] <= 77 and 'TRNA' in m['title'].upper() and len(cls.lib.chain_pairs(k)) >= 18
              and not set(cls.lib.chain_seq(k)) - set('ACGU') and not np.isnan(cls.lib.chain_xyz(k)).any()]
        cls.hit = None
        for k in ok[:12]:                                             # a query with a relative of 55-85% identity
            q = cls.lib.chain_seq(k)
            hits = T.search(q, cls.lib, exclude=(cls.lib.meta[k]['pdb'],), max_hits=8, structure=True, refine=True)
            far = [h for h in hits if 0.55 <= h['identity'] <= 0.85 and h['coverage'] >= 0.8]
            if far:
                cls.query, cls.k, cls.hit = q, k, far[0]
                break

    def setUp(self):
        if self.hit is None:
            self.skipTest('no tRNA with a distant relative among the first candidates')

    def f1(self, hy):
        truth = {(min(int(a), int(b)), max(int(a), int(b))) for a, b in self.lib.chain_pairs(self.k)}
        got = {tuple(sorted(p)) for p in hy['pairs']} | {tuple(sorted(p)) for p in hy['restraints']}
        return 2 * len(got & truth) / (len(got) + len(truth))

    def test_released_residues_take_nothing_from_the_template(self):
        hy = T.hypothesis(self.query, self.hit, self.lib, release=True, complete=True)
        rel = set(hy['released'])
        r = hy['distance_restraints']
        self.assertFalse(rel & set(r['i']))
        self.assertFalse(rel & set(r['j']))
        self.assertFalse(rel & {int(x) for x in hy['torsions']})
        self.assertFalse(rel & {int(x) for x in hy['template_atoms']['atoms']})
        old = T.hypothesis(self.query, self.hit, self.lib, release=False, complete=False)
        self.assertEqual(old['released'], [])

    def test_the_secondary_structure_is_not_worse(self):
        old = T.hypothesis(self.query, self.hit, self.lib, release=False, complete=False)
        new = T.hypothesis(self.query, self.hit, self.lib, release=True, complete=True)
        self.assertGreaterEqual(self.f1(new) + 0.05, self.f1(old))
        self.assertGreater(self.f1(new), 0.7)

    def test_setting_and_2_5_0_behaviour(self):
        # on by default: the two alignment steps; helix completion and release were tested and stay off
        self.assertEqual(T.refine_steps(PredictConfig().template_refine), {'segments', 'snap'})
        self.assertFalse(T.SNAP_SEQUENCE_HITS)
        q, lib = self.query, self.lib
        ex = (lib.meta[self.k]['pdb'],)
        a = T.search(q, lib, exclude=ex, max_hits=8, structure=True, refine=False, rearranged=False)
        saved = (T.STRUCT_SEGMENTS, T.SNAP_HELICES)
        try:
            T.STRUCT_SEGMENTS = T.SNAP_HELICES = False                # the module switches are the 2.5.0 values
            b = T.search(q, lib, exclude=ex, max_hits=8, structure=True, rearranged=False)
        finally:
            T.STRUCT_SEGMENTS, T.SNAP_HELICES = saved
        self.assertEqual([(h['pdb'], h['chain'], h['aligned']) for h in a], [(h['pdb'], h['chain'], h['aligned']) for h in b])


class TestPseudoknotContacts(unittest.TestCase):
    """search.Scorer(restraint_mode='contact'): a crossing pair only has to be near (C1'-C1' <= 12 A)."""

    def test_contact_is_one_sided(self):
        from rnafold3d.fold import FoldModel
        from rnafold3d.search import Scorer, CONTACT_MAX
        seq, pairs = 'GGCACUUCGGUGCC', [(0, 13), (1, 12), (2, 11), (3, 10), (4, 9)]
        model = FoldModel(seq, pairs, explicit_loops=True)
        model.set_loops_active(True)
        model.sample_torsions(np.random.default_rng(3))
        model.build()
        idx = model.idx
        c1 = np.array([model.xyz[idx[(r, "C1'")]] for r in range(len(seq))])
        d = {(i, j): float(np.linalg.norm(c1[i] - c1[j])) for i in range(len(seq)) for j in range(i + 4, len(seq))}
        near = min(d, key=d.get)
        far = max(d, key=d.get)
        self.assertLess(d[near], CONTACT_MAX)
        self.assertGreater(d[far], CONTACT_MAX + 1.0)
        self.assertEqual(CONTACT_MAX, 12.0)
        free = Scorer(model)(detail=True)['restraint']
        self.assertEqual(free, 0.0)
        ok = Scorer(model, restraints=[near], restraint_mode='contact')
        self.assertAlmostEqual(ok(detail=True)['restraint'], 0.0, places=6)
        off = Scorer(model, restraints=[far], restraint_mode='contact')
        self.assertAlmostEqual(off(detail=True)['restraint'], off.w.restraint * (d[far] - CONTACT_MAX) ** 2, places=3)
        strict = Scorer(model, restraints=[far])                    # base-pair geometry asks for 10.5 A
        self.assertGreater(strict(detail=True)['restraint'], off(detail=True)['restraint'])

    def test_option_is_known_to_the_command_line(self):
        cli = (ROOT / 'src' / 'rnafold3d' / 'cli.py').read_text(encoding='utf-8')
        self.assertIn("choices=('contacts', 'auto', 'off')", cli)


@unittest.skipUnless(T.LIBRARY_FILE.exists(), 'template library not installed')
class TestRearrangedSearch(unittest.TestCase):
    """A library tRNA, cut in the anticodon loop and joined at its former ends, against the library."""

    @classmethod
    def setUpClass(cls):
        cls.lib = T.load_library()
        cls.k = next(k for k, m in enumerate(cls.lib.meta)
                     if 74 <= m['length'] <= 77 and 'TRNA' in m['title'].upper() and len(cls.lib.chain_pairs(k)) >= 18
                     and not set(cls.lib.chain_seq(k)) - set('ACGU') and not np.isnan(cls.lib.chain_xyz(k)).any())
        seq = cls.lib.chain_seq(cls.k)
        cls.cut = 35
        cls.query = seq[cls.cut:] + 'AAAA' + seq[:cls.cut]
        cls.scan = T.sw_scan(cls.query, cls.lib)

    def hit(self, rearranged):
        hits = T.search(self.query, self.lib, scan=self.scan, max_hits=8, rearranged=rearranged)
        return next(h for h in hits if h['chain_index'] == self.k)

    def test_coverage(self):
        off, on = self.hit(False), self.hit(True)
        self.assertLess(off['coverage'], 0.6)
        self.assertEqual(off['rearranged'], 0)
        self.assertGreater(on['coverage'], 0.9)
        self.assertEqual(on['rearranged'], 1)

    def test_parts_are_restrained_to_each_other(self):
        on = self.hit(True)
        hy = T.hypothesis(self.query, on, self.lib)
        first = len(self.lib.chain_seq(self.k)) - self.cut                 # query residues of the first part
        r = hy['distance_restraints']
        across = sum(1 for i, j in zip(r['i'], r['j']) if min(i, j) < first and max(i, j) >= first + 4)
        self.assertGreater(across, 100)
        # acceptor stem: the former 5' and 3' ends pair across the linker
        self.assertTrue(any(i < first and j >= first + 4 for i, j in hy['pairs']))


class TestCasp17Benchmark(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location('casp17_compare', ROOT / 'benchmark' / 'casp17' / 'compare.py')
        cls.C = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.C)

    def test_targets(self):
        ts = self.C.TARGETS
        self.assertEqual(len(ts), len({t['id'] for t in ts}))
        self.assertGreaterEqual(len(ts), 30)
        for t in ts:
            self.assertEqual(len(t['sequence']), t['length'], t['id'])
            self.assertFalse(set(t['sequence']) - set('ACGU'), t['id'])
            self.assertLessEqual(t['length'], 400)
        with_pdb = {t['id']: t['pdb'] for t in ts if t.get('pdb')}
        self.assertEqual(with_pdb.get('R2304'), '11EH')
        for t in ts:                               # a reference from the PDB was released after the template cutoff
            if t.get('pdb'):
                self.assertGreater(t['pdb_released'], self.C.CUTOFF, t['id'])

    def test_design_inside_a_scaffold_is_mapped_in_two_parts(self):
        design = random_sequence(100, 11)
        scaffold = random_sequence(300, 12)
        deposited = design[:48] + scaffold + design[52:]                   # the target has a 4-nt loop instead
        m = self.C._align(design, deposited)
        self.assertGreaterEqual(len(m), 94)
        self.assertEqual(m[0], 0)
        self.assertEqual(m[99], len(deposited) - 1)
        self.assertNotIn(49, m)


class TestStructureFileAssociation(unittest.TestCase):
    EXT = ('.pdb', '.cif', '.mmcif', '.ent')

    def test_windows_installer(self):
        iss = (ROOT / 'packaging' / 'windows' / 'RCV.iss').read_text(encoding='utf-8')
        self.assertIn('Name: "assocstruct"', iss)
        task = next(l for l in iss.splitlines() if l.startswith('Name: "assocstruct"'))
        self.assertNotIn('unchecked', task, 'structure files are linked to RCV unless the user unticks the task')
        for ext in self.EXT:
            self.assertRegex(iss, r'Subkey: "Software\\Classes\\%s"[^\n]*RCV\.Structure' % re.escape(ext))
            self.assertRegex(iss, r'Subkey: "Software\\Classes\\%s\\OpenWithProgids"' % re.escape(ext))

    def test_store_package_and_linux(self):
        man = (ROOT / 'packaging' / 'windows' / 'msix' / 'AppxManifest.xml.in').read_text(encoding='utf-8')
        for ext in self.EXT:
            self.assertRegex(man, r'<uap:FileType[^>]*>%s</uap:FileType>' % re.escape(ext))
        desktop = (ROOT / 'packaging' / 'linux' / 'rcv.desktop').read_text(encoding='utf-8')
        mime = (ROOT / 'packaging' / 'linux' / 'rcv-mime.xml').read_text(encoding='utf-8')
        for mt, pattern in (('chemical/x-pdb', '*.pdb'), ('chemical/x-cif', '*.cif'), ('chemical/x-mmcif', '*.mmcif')):
            self.assertIn(mt, desktop)
            self.assertIn(mt, mime)
            self.assertIn(pattern, mime)

    def test_every_linked_format_is_one_rcv_opens(self):
        from rcv.data import STRUCT_EXT
        self.assertEqual(set(self.EXT), set(STRUCT_EXT))


class TestInterfaceDefaults(unittest.TestCase):
    def test_base_pairing_is_the_default_colour(self):
        colors = (STATIC / 'js' / 'colors.js').read_text(encoding='utf-8')
        self.assertIn("export const DEFAULT_SCHEME = 'pairing';", colors)
        self.assertRegex(colors, r"id: 'pairing'")
        app = (STATIC / 'js' / 'app.js').read_text(encoding='utf-8')
        self.assertIn('colorScheme: this.prefs.colorScheme || DEFAULT_SCHEME', app)
        self.assertIn('schemeDefault077', app, 'the stored former default is moved once; a later choice is kept')

    def test_theme_has_no_gray_page(self):
        css = (STATIC / 'css' / 'app.css').read_text(encoding='utf-8')
        light = css[css.index(':root {'):css.index(':root[data-theme="dark"] {')]
        self.assertIn('--page: #ffffff;', light)
        self.assertIn('--surface: #ffffff;', light)
        self.assertIn('--chrome: #14356b;', light)
        for old in ('#f3f2ee', '#fcfcfb', '#f6f5f1', '#52514e', '#898781', 'radial-gradient(1200px'):
            self.assertNotIn(old, css)
        self.assertNotIn('#f3f2ee', (ROOT / 'src' / 'rcv' / 'desktop.py').read_text(encoding='utf-8'))
        self.assertNotIn('#f3f2ee', (ROOT / 'src' / 'rcv' / 'htmlexport.py').read_text(encoding='utf-8'))

    def test_text_contrast_of_the_theme(self):
        def lum(h):
            v = [int(h[k:k + 2], 16) / 255 for k in (1, 3, 5)]
            v = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in v]
            return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]

        def ratio(a, b):
            la, lb = sorted((lum(a), lum(b)), reverse=True)
            return (la + 0.05) / (lb + 0.05)
        css = (STATIC / 'css' / 'app.css').read_text(encoding='utf-8')
        for name, start, end in (('light', ':root {', ':root[data-theme="dark"] {'),
                                 ('dark', ':root[data-theme="dark"] {', '* { box-sizing')):
            block = css[css.index(start):css.index(end)]
            tok = dict(re.findall(r'--([\w-]+):\s*(#[0-9a-fA-F]{6});', block))
            for text in ('text', 'text-2', 'text-3'):
                for back in ('surface', 'surface-2'):
                    self.assertGreaterEqual(ratio(tok[text], tok[back]), 4.5, f'{name}: --{text} on --{back}')
        light = dict(re.findall(r'--([\w-]+):\s*(#[0-9a-fA-F]{6});', css[css.index(':root {'):css.index(':root[data-theme="dark"] {')]))
        self.assertGreaterEqual(ratio('#ffffff', light['chrome']), 7.0)

    def test_new_background_names_are_translated(self):
        colors = (STATIC / 'js' / 'colors.js').read_text(encoding='utf-8')
        block = colors[colors.index('export const BACKGROUNDS'):]
        block = block[:block.index('];')]
        labels = re.findall(r"label: '([^']+)'", block)
        self.assertIn('Ice blue', labels)
        self.assertNotIn('Light gray', labels)
        self.assertNotIn('Slate', labels)
        for f in sorted((STATIC / 'i18n').glob('*.json')):
            d = json.loads(f.read_text(encoding='utf-8'))['strings']
            for label in labels:
                self.assertIn(label, d, f'{f.name}: {label}')


if __name__ == '__main__':
    unittest.main()
