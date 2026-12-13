"""0.7.8, engine 2.7.0: a 3D model from another program as a template (extmodel.py), templates of remote relatives
through covariance models (family.py, predict.given_alignments), and the dated supplement of the template library
that date-restricted benchmarks use (templates.Library.extend / allowed).

Nothing here needs the network. The tests that run Infernal are skipped where it is not installed.
"""
import csv
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))

from rnafold3d import templates as T          # noqa: E402
from rnafold3d.predict import predict, PredictConfig   # noqa: E402

try:
    import RNA  # noqa: F401
    HAVE_VIENNA = True
except ImportError:
    HAVE_VIENNA = False


def builder():
    spec = importlib.util.spec_from_file_location('build_template_library', ROOT / 'tools' / 'build_template_library.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def c4_of(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('ATOM') and line[12:16].strip() == "C4'":
            out[int(line[22:26])] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    return np.array([out[k] for k in sorted(out)])


def rmsd(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    u, _s, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    return float(np.sqrt(np.mean(np.sum((a @ (u @ np.diag([1, 1, d]) @ vt) - b) ** 2, axis=1))))


@unittest.skipUnless(HAVE_VIENNA, 'ViennaRNA is not installed')
class TestTemplateModel(unittest.TestCase):
    """A model of the query from another source guides the search like a library template."""

    SEQ = 'GGGACUGACGAUCACGCAGUCUAU'       # a hairpin with a bulge: the model is the engine's own first conformer

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = Path(cls.tmp.name)
        cfg = PredictConfig(n_models=1, trajectories=3, seed=3, anneal_steps=300, workers=1, templates='off', motifs='off')
        cls.first = predict(cls.SEQ, d / 'first', config=cfg, log=None)
        cls.model = d / 'first' / cls.first['conformers'][0]['files']['pdb']
        cfg2 = PredictConfig(n_models=2, trajectories=4, seed=11, anneal_steps=300, workers=1, templates='off',
                             motifs='off', template_models=(str(cls.model),))
        cls.second = predict(cls.SEQ, d / 'second', config=cfg2, log=None)
        cls.dir = d

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_hypothesis_takes_the_pairs_and_distances_of_the_model(self):
        from rnafold3d.extmodel import hypothesis
        from rnafold3d.annotate import dotbracket_to_pairs
        hy = hypothesis(self.SEQ, self.model)
        want = {(i - 1, j - 1) for i, j in dotbracket_to_pairs(
            ''.join(c if c in '().' else '.' for c in self.first['conformers'][0]['secondary_structure']))}
        self.assertEqual(set(hy['pairs']), want)
        self.assertEqual(hy['covered'], 1.0)
        x = c4_of(self.model)
        r = hy['distance_restraints']
        self.assertGreater(len(r['i']), 100)
        for i, j, dist in list(zip(r['i'], r['j'], r['d']))[::17]:
            self.assertAlmostEqual(float(np.linalg.norm(x[i] - x[j])), dist, delta=0.02)
        self.assertEqual(set(hy['torsions']), set(range(len(self.SEQ))))
        self.assertEqual(len(hy['template_atoms']['atoms']), len(self.SEQ))

    def test_first_conformer_follows_the_model(self):
        c = self.second['conformers'][0]
        self.assertEqual(c['template'], f'model {self.model.name}')
        self.assertTrue(c['validation']['passed'])
        self.assertLess(rmsd(c4_of(self.dir / 'second' / c['files']['pdb']), c4_of(self.model)), 2.0)

    def test_the_manifest_names_the_model(self):
        models = self.second['input']['templates']['models']
        self.assertEqual(len(models), 1)
        self.assertTrue(models[0]['used'])
        self.assertEqual(models[0]['coverage'], 1.0)
        self.assertEqual(list(self.second['parameters']['template_models']), [str(self.model)])

    def test_a_model_of_another_rna_is_refused_and_the_run_goes_on(self):
        other = self.dir / 'other.pdb'
        cfg = PredictConfig(n_models=1, trajectories=2, seed=5, anneal_steps=200, workers=1, templates='off', motifs='off')
        m = predict('GGCGCAAGCC', self.dir / 'o', dbn='(((....)))', config=cfg, log=None)
        other.write_text((self.dir / 'o' / m['conformers'][0]['files']['pdb']).read_text())
        cfg2 = PredictConfig(n_models=1, trajectories=2, seed=5, anneal_steps=200, workers=1, templates='off',
                             motifs='off', template_models=(str(other),))
        m2 = predict(self.SEQ, self.dir / 'refused', config=cfg2, log=None)
        self.assertFalse(m2['input']['templates']['models'][0]['used'])
        self.assertNotIn('template', m2['conformers'][0])

    def test_with_a_given_secondary_structure_the_model_is_set_aside_and_said_so(self):
        cfg = PredictConfig(n_models=1, trajectories=2, seed=5, anneal_steps=200, workers=1, templates='off',
                            motifs='off', template_models=(str(self.model),))
        lines = []
        m = predict('GGCGCAAGCC', self.dir / 'given2d', dbn='(((....)))', config=cfg, log=lines.append)
        models = m['input']['templates']['models']
        self.assertEqual([x['used'] for x in models], [False])
        self.assertIn('secondary structure', models[0]['reason'])
        self.assertTrue(any('template models not used' in str(l) for l in lines))
        self.assertNotIn('template', m['conformers'][0])

    def test_a_model_written_without_label_numbers_is_read(self):
        # the model as OpenMM would write it after a relaxation: residue numbers in auth_seq_id only
        from rnafold3d.extmodel import read_model
        cols = ('group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
                'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy',
                'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num')
        rows, k = [], 1
        for line in self.model.read_text().splitlines():
            if line.startswith('ATOM'):
                nm = line[12:16].strip()
                q = f'"{nm}"' if "'" in nm else nm
                rows.append(f"ATOM {k} {nm[0]} {q} . {line[17:20].strip()} Axp . . ? {float(line[30:38]):.3f} "
                            f"{float(line[38:46]):.3f} {float(line[46:54]):.3f} 1 0 {int(line[22:26])} A 1")
                k += 1
        f = self.dir / 'relaxed.cif'
        f.write_text('\n'.join(['data_openmm', '#', 'loop_'] + [f'_atom_site.{c}' for c in cols] + rows + ['#']) + '\n')
        res = read_model(f, self.SEQ)
        self.assertEqual(sorted(res), list(range(len(self.SEQ))))
        self.assertAlmostEqual(float(np.linalg.norm(res[3]["C4'"] - c4_of(self.model)[3])), 0.0, delta=0.002)

    def test_option_is_known_to_the_command_line(self):
        cli = (ROOT / 'src' / 'rnafold3d' / 'cli.py').read_text(encoding='utf-8')
        self.assertIn("'--template-model', action='append'", cli)
        self.assertIn('template_models=tuple(a.template_model or ())', cli)


class TestClosureRescue(unittest.TestCase):
    """A template model whose loop cannot be closed is no longer dropped: the rest of the chain gives way."""

    SEQ = 'GGGCAAGGCCUUCGGGCCAGCCC'          # two helices joined by an internal loop (2 nt and 1 nt), and a hairpin
    DBN = '((((..((((....)))).))))'

    def closed_model(self, seed=1):
        from rnafold3d.annotate import dotbracket_to_pairs
        from rnafold3d.fold import FoldModel
        from rnafold3d.loops import TorsionPrior, close_linker
        rng = np.random.default_rng(seed)
        m = FoldModel(self.SEQ, [(i - 1, j - 1) for i, j in dotbracket_to_pairs(self.DBN)], explicit_loops=True)
        m.set_active_loops(set())
        m.sample_torsions(rng)
        m.build()
        prior = TorsionPrior(m.geom)
        for L in sorted(m.loop_linkers, key=lambda L: (L.kind != 'closure', L.n)):
            self.assertTrue(close_linker(m, L, rng, prior).get('closed'))
            m.set_active_loops(m.active_loops | {L.id})
        return m, rng, prior

    @staticmethod
    def gap(m, L):
        from rnafold3d.loops import loop_gap
        g = loop_gap(m, L)[0]
        return float(np.sqrt(g @ g / 3.0))

    def own_ccd(self, m, L):
        from rnafold3d.loops import ccd_close
        close_at = getattr(L, 'close_at', 'p')
        frozen = {(L.b, 'beta'), (L.b, 'gamma')} if close_at == 'p' else set()
        return ccd_close(m, L, m.tor, m.puck, close_at=close_at, frozen=frozen)[0]

    def test_closed_loops_have_no_gap_and_are_left_alone(self):
        from rnafold3d.loops import joint_close
        m, _rng, _prior = self.closed_model()
        self.assertTrue(all(self.gap(m, L) <= 0.031 for L in m.loop_linkers))
        before = m.xyz.copy()
        rep = joint_close(m)
        self.assertTrue(rep['closed'])
        self.assertEqual(rep['iterations'], 0)
        np.testing.assert_allclose(m.xyz[m.present], before[m.present], atol=1e-6)

    def test_a_loop_out_of_reach_is_closed_by_the_rest_of_the_chain(self):
        from rnafold3d.loops import joint_close, finish_closure
        m, rng, prior = self.closed_model()
        L = next(x for x in m.loop_linkers if x.kind == 'closure')
        # turn a torsion of the other strand: the helix swings away and the loop's own torsions cannot follow
        k = next(k for k in m.active_dofs if m.dofs[k].res == 19 and m.dofs[k].name == 'beta')
        self.assertTrue(any(x.id == L.id for x in m.dof_loops[k]))
        m.rotate(k, 60.0)
        self.assertGreater(self.gap(m, L), 5.0)
        self.assertFalse(self.own_ccd(m, L))
        rep = joint_close(m, [L])
        self.assertTrue(rep['closed'])
        self.assertLessEqual(rep['iterations'], 20)
        self.assertLessEqual(rep['gap_after_A'], 0.02)
        self.assertGreater(rep['moved_rms_A'], 0.5)                     # the other parts did move
        self.assertTrue(all(self.gap(m, x) <= 0.031 for x in m.loop_linkers))
        order = sorted(m.loop_linkers, key=lambda x: (x.kind != 'closure', x.n))
        self.assertTrue(all(finish_closure(m, x, rng, prior, keep_closed=True).get('closed') for x in order))

    def test_a_hairpin_loop_has_nothing_that_can_give_way_and_the_model_is_put_back(self):
        from rnafold3d.fold import TOR
        from rnafold3d.loops import joint_close
        m, _rng, _prior = self.closed_model()
        H = next(x for x in m.loop_linkers if x.kind == 'hairpin')
        m.tor[H.loop[0], TOR['alpha']] += 70.0
        m._build_linker(H)
        self.assertGreater(self.gap(m, H), 0.5)
        before = (m.xyz.copy(), m.tor.copy())
        rep = joint_close(m, [H])
        self.assertFalse(rep['closed'])
        np.testing.assert_array_equal(m.tor, before[1])
        np.testing.assert_array_equal(m.xyz, before[0])

    def test_rescued_models_rank_after_the_other_models_of_their_template(self):
        from rnafold3d.predict import _order_template_models

        def r(score, rescued=False, fit=True, kept=True):
            out = {'score_3d': score, 'template_fit': {'accepted': fit}}
            if rescued:
                out['closure_rescue'] = {'final': {'closed': True}}
            if kept:
                out['template_loops'] = 'keep'
            return out
        first = [r(50.0, rescued=True), r(90.0), r(80.0), r(60.0, rescued=True)]
        second = [r(40.0, rescued=True), r(70.0, rescued=True)]          # a template with rescued models only
        _order_template_models({0: first, 1: second}, refit=True)
        order = sorted(first + second, key=lambda x: x['rank_key'])
        self.assertEqual([x['score_3d'] for x in order], [80.0, 40.0, 90.0, 70.0, 50.0, 60.0])
        # kept with its fit, kept without it, finished without the restraints (loose) with a fit, loose without:
        # in this order whatever the scores; only the last kind leaves its template and goes behind every model
        a, b, c, d = r(900.0), r(700.0, fit=False), r(5.0, kept=False), r(1.0, fit=False, kept=False)
        other = [r(950.0), r(960.0)]
        _order_template_models({0: [d, c, b, a], 1: other}, refit=True)
        order = sorted([a, b, c, d] + other, key=lambda x: x['rank_key'])
        self.assertEqual([x['score_3d'] for x in order], [900.0, 950.0, 700.0, 960.0, 5.0, 1.0])
        # as up to 2.6.0 (no model is marked as kept): a rejected fit goes last, the others by score
        old = [r(30.0, kept=False), r(10.0, fit=False, kept=False), r(20.0, kept=False)]
        _order_template_models({0: old}, refit=True)
        self.assertEqual([x['score_3d'] for x in sorted(old, key=lambda x: x['rank_key'])], [20.0, 30.0, 10.0])
        _order_template_models({0: old}, refit=False)
        self.assertEqual([x['score_3d'] for x in sorted(old, key=lambda x: x['rank_key'])], [10.0, 20.0, 30.0])

    def test_only_template_trajectories_are_rescued_and_the_run_records_it(self):
        from unittest import mock
        from rnafold3d import predict as PRED
        self.assertTrue(PredictConfig().closure_rescue)
        seq = TestTemplateModel.SEQ
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            free = PredictConfig(n_models=1, trajectories=3, seed=3, anneal_steps=300, workers=1, templates='off', motifs='off')
            with mock.patch.object(PRED, 'joint_close', side_effect=AssertionError('not for a free trajectory')):
                first = predict(seq, d / 'first', config=free, log=None)
            self.assertEqual(first['statistics']['closure_rescued'], 0)
            model = d / 'first' / first['conformers'][0]['files']['pdb']
            real = PRED.finish_closure

            def fails_once(m, L, rng, prior, **kw):
                # the first loop of every trajectory's first pass is reported as not closed, as a failed regrowth does
                if not getattr(m, 'failed_once', False):
                    m.failed_once = True
                    m.present[L.atoms] = False
                    return {'a': L.a + 1, 'b': L.b + 1, 'n': L.n, 'kind': L.kind, 'closed': False, 'method': 'regrow'}
                return real(m, L, rng, prior, **kw)
            for on, name in ((True, 'on'), (False, 'off')):
                # off: with the end of the trajectory as up to 2.6.0 as well, so that nothing else steps in
                cfg = PredictConfig(n_models=1, trajectories=3, seed=11, anneal_steps=300, workers=1, templates='off',
                                    motifs='off', template_models=(str(model),), max_structures=1, closure_rescue=on,
                                    template_loops='keep' if on else 'regrow')
                with mock.patch.object(PRED, 'finish_closure', fails_once):
                    man = predict(seq, d / name, config=cfg, log=None)
                val = json.loads((d / name / 'metadata' / 'validation.json').read_text())
                source = {h['id']: h.get('source') or '' for h in man['input']['secondary_structures']}
                with open(d / name / 'metadata' / 'scores.csv', newline='') as fh:
                    from_model = {r['trajectory'] for r in csv.DictReader(fh) if source[r['ss_id']].startswith('template model')}
                self.assertTrue(from_model)
                rescued = {k for k, v in val.items() if v.get('closure_rescue')}
                lost = {k for k, v in val.items() if 'loop_closure_failed' in v['reasons']}
                if on:
                    self.assertEqual(rescued, from_model)       # the trajectories that follow the model, and only they
                    self.assertTrue(all(val[k]['closure_rescue']['final']['closed'] for k in rescued))
                    self.assertGreaterEqual(man['statistics']['closure_rescued'], 1)
                    self.assertEqual(lost, set(val) - from_model)
                else:
                    self.assertFalse(rescued)
                    self.assertEqual(man['statistics']['closure_rescued'], 0)
                    self.assertEqual(lost, set(val))


class TestTemplateShapeKept(unittest.TestCase):
    """The end of a template trajectory (final closure, clash relief) keeps what the search fitted to the template."""

    def test_loop_relaxation_respects_an_extra_score(self):
        from rnafold3d.loops import relax_loop
        m, rng, prior = TestClosureRescue().closed_model(seed=2)
        H = next(x for x in m.loop_linkers if x.kind == 'hairpin')
        atoms = np.array([m.idx[(r, "C4'")] for r in H.loop])
        start = m.xyz[atoms].copy()
        state = (m.xyz.copy(), m.tor.copy(), m.puck.copy())
        moved = []
        for extra in (None, lambda: 500.0 * float(np.sum((m.xyz[atoms] - start) ** 2))):
            m.xyz[:], m.tor[:], m.puck[:] = state
            relax_loop(m, H, np.random.default_rng(5), prior, steps=80, close_at=getattr(H, 'close_at', 'p'), extra=extra)
            moved.append(float(np.sqrt(np.mean(np.sum((m.xyz[atoms] - start) ** 2, axis=1)))))
        self.assertGreater(moved[0], 1.0)           # by clashes and torsions alone the loop wanders
        self.assertLess(moved[1], 0.3)              # held by the extra score it stays
        self.assertLess(moved[1], 0.25 * moved[0])

    def test_final_relief_passes_the_extra_score_to_loops_and_chain_ends(self):
        from rnafold3d.annotate import dotbracket_to_pairs
        from rnafold3d.fold import FoldModel
        from rnafold3d.loops import TorsionPrior, close_linker, final_relief
        seq, dbn = 'AAAAAAGGGCUUCGGCCCAAAAAA', '......((((....))))......'      # a hairpin with two free ends
        rng = np.random.default_rng(4)
        m = FoldModel(seq, [(i - 1, j - 1) for i, j in dotbracket_to_pairs(dbn)], explicit_loops=True)
        m.set_active_loops(set())
        m.sample_torsions(rng)
        m.build()
        prior = TorsionPrior(m.geom)
        for L in m.loop_linkers:
            self.assertTrue(close_linker(m, L, rng, prior).get('closed'))
            m.set_active_loops(m.active_loops | {L.id})
        ends = np.array([m.idx[(r, "C4'")] for r in (0, 1, 2, 21, 22, 23)])
        start = m.xyz[ends].copy()
        state = (m.xyz.copy(), m.tor.copy(), m.puck.copy())
        moved = []
        for extra in (None, lambda: 500.0 * float(np.sum((m.xyz[ends] - start) ** 2))):
            m.xyz[:], m.tor[:], m.puck[:] = state
            rep = final_relief(m, np.random.default_rng(6), prior, extra=extra)
            self.assertEqual(rep['tail_steps'], 400)
            moved.append(float(np.sqrt(np.mean(np.sum((m.xyz[ends] - start) ** 2, axis=1)))))
        self.assertLess(moved[1], 0.3)
        self.assertLessEqual(moved[1], moved[0])

    def _guided_run(self, d, name, patches, **settings):
        """A small run that follows a model (as TestTemplateModel), with engine functions replaced; returns the
        results of the trajectories that follow the model."""
        from unittest import mock
        from rnafold3d import predict as PRED
        seq = TestTemplateModel.SEQ
        if not (d / 'first').exists():
            free = PredictConfig(n_models=1, trajectories=3, seed=3, anneal_steps=300, workers=1, templates='off', motifs='off')
            predict(seq, d / 'first', config=free, log=None)
        model = next((d / 'first' / 'conformations').glob('conf_001.pdb'))
        got, real = [], PRED._run_trajectory

        def capture(job):
            r = real(job)
            if job['hypothesis'].get('torsions'):
                got.append(r)
            return r
        cfg = PredictConfig(n_models=1, trajectories=3, seed=11, anneal_steps=300, workers=1, templates='off',
                            motifs='off', template_models=(str(model),), max_structures=1, template_loops='keep',
                            **settings)
        with mock.patch.object(PRED, '_run_trajectory', capture):
            with mock.patch.multiple(PRED, **patches):
                predict(seq, d / name, config=cfg, log=None)
        self.assertTrue(got)
        return got

    def test_a_model_that_cannot_be_kept_valid_is_finished_as_before(self):
        from rnafold3d import predict as PRED
        real_relief, real_validate = PRED.final_relief, PRED.validate_model
        state = {'kept': False}

        def relief(model, rng, prior, **kw):
            state['kept'] = kw.get('extra') is not None            # the template-aware ending passes the restraints
            return real_relief(model, rng, prior, **kw)

        def validate(seq, residues, pairs, geom, **kw):
            v = real_validate(seq, residues, pairs, geom, **kw)
            if state['kept'] and kw.get('max_report', 1) != 0:      # every model of the template-aware ending fails
                v = {**v, 'passed': False, 'issue_counts': {'chirality': 1}, 'issues': [{'kind': 'chirality', 'residue': 3}]}
            return v
        with tempfile.TemporaryDirectory() as tmp:
            got = self._guided_run(Path(tmp), 'fallback', {'final_relief': relief, 'validate_model': validate})
        self.assertTrue(all(r['status'] == 'valid' for r in got))
        self.assertEqual({r['template_loops'] for r in got}, {'regrow'})

    def test_a_kept_model_is_regularised_again_when_one_pass_leaves_a_bond_angle(self):
        from rnafold3d import predict as PRED
        real_relief, real_validate = PRED.final_relief, PRED.validate_model
        calls = {'n': 0}

        def relief(model, rng, prior, **kw):
            calls['n'] = 0                                          # a new ending starts its validations here
            return real_relief(model, rng, prior, **kw)

        def validate(seq, residues, pairs, geom, **kw):
            v = real_validate(seq, residues, pairs, geom, **kw)
            if kw.get('max_report', 1) == 0:
                return v
            calls['n'] += 1
            if calls['n'] <= 3:                # the model, its one fit and the first regularisation: a bond angle left
                v = {**v, 'passed': False, 'issue_counts': {'bond_angle': 1}, 'issues': [{'kind': 'bond_angle', 'residue': 3}]}
            return v
        with tempfile.TemporaryDirectory() as tmp:
            got = self._guided_run(Path(tmp), 'again', {'final_relief': relief, 'validate_model': validate},
                                   template_fit_attempts=1)
        self.assertTrue(all(r['status'] == 'valid' and r['template_loops'] == 'keep' for r in got))
        self.assertEqual({r['regularized']['rounds'] for r in got}, {2})

    def test_the_option_keeps_the_template_restraints_to_the_end(self):
        seq = TestTemplateModel.SEQ
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            free = PredictConfig(n_models=1, trajectories=3, seed=3, anneal_steps=300, workers=1, templates='off', motifs='off')
            first = predict(seq, d / 'first', config=free, log=None)
            model = d / 'first' / first['conformers'][0]['files']['pdb']
            dev = {}
            for mode in ('regrow', 'keep'):
                cfg = PredictConfig(n_models=1, trajectories=3, seed=11, anneal_steps=300, workers=1, templates='off',
                                    motifs='off', template_models=(str(model),), max_structures=1, template_loops=mode)
                man = predict(seq, d / mode, config=cfg, log=None)
                c = man['conformers'][0]
                self.assertTrue(c['secondary_structure_id'])
                dev[mode] = c['template_restraints']['rms_deviation_A']
                self.assertEqual(man['parameters']['template_loops'], mode)
                # the run's files say how every template trajectory was finished ('keep' only when asked for)
                val = json.loads((d / mode / 'metadata' / 'validation.json').read_text())
                said = {v.get('template_loops') for v in val.values() if 'template_fit_accepted' in v}
                self.assertEqual(said, {'keep'} if mode == 'keep' else {None})
            self.assertLess(dev['keep'], 1.5)
            self.assertLessEqual(dev['keep'], dev['regrow'] + 0.05)


def _pairs_of(dbn):
    stack, out = [], []
    for i, c in enumerate(dbn):
        if c == '(':
            stack.append(i)
        elif c == ')':
            out.append((stack.pop(), i))
    return sorted(out)


class TestTemplateTree(unittest.TestCase):
    """fold.FoldModel(known=): with a template, a multiloop is opened next to a stem the template does not place
    (engine 2.7.0; before, always at its longest linker, which could leave two parts of the template joined only
    through helices that have none)."""

    # a three-way junction: stem A closes it; hairpins B and C inside; linkers A>B 7 nt, B>C 2 nt, C>A 1 nt
    SEQ = 'GGGG' 'AAAAAAA' 'GGGGAAAACCCC' 'AA' 'GCGCAAAAGCGC' 'A' 'CCCC'
    DBN = '((((' '.......' '((((....))))' '..' '((((....))))' '.' '))))'
    B = range(11, 23)
    C = range(25, 37)

    def closures(self, known=None):
        from rnafold3d.fold import FoldModel
        m = FoldModel(self.SEQ, _pairs_of(self.DBN), known=known)
        return sorted((L.a, L.b, L.n) for L in m.linkers if L.kind == 'closure' and L.body_a != L.body_b), m

    def test_without_a_template_the_longest_linker_closes_the_multiloop(self):
        c, m = self.closures()
        self.assertEqual(c, [(3, 11, 7)])
        self.assertFalse(m.tree_follows_template)

    def test_a_template_that_places_every_stem_changes_nothing(self):
        everything = set(range(len(self.SEQ)))
        c, m = self.closures(everything)
        self.assertEqual(c, [(3, 11, 7)])
        self.assertFalse(m.tree_follows_template)
        # a residue of a linker that the template does not have is not a reason either
        c, m = self.closures(everything - {5, 6, 23})
        self.assertEqual(c, [(3, 11, 7)])
        self.assertFalse(m.tree_follows_template)

    def test_the_multiloop_is_opened_next_to_the_stem_without_a_template(self):
        # hairpin C has no template: A and B stay joined by their own linker, and the multiloop opens between B and C
        c, m = self.closures(set(range(len(self.SEQ))) - set(self.C))
        self.assertEqual(c, [(22, 25, 2)])
        self.assertTrue(m.tree_follows_template)
        self.assertEqual({(L.a, L.b): L.kind for L in m.linkers}[(3, 11)], 'tree')
        # hairpin B without a template instead: the multiloop already opens next to it, the tree stays
        c, m = self.closures(set(range(len(self.SEQ))) - set(self.B))
        self.assertEqual(c, [(3, 11, 7)])
        self.assertFalse(m.tree_follows_template)

    def test_the_same_model_when_the_tree_does_not_change(self):
        from rnafold3d.fold import FoldModel
        a = FoldModel(self.SEQ, _pairs_of(self.DBN))
        b = FoldModel(self.SEQ, _pairs_of(self.DBN), known=set(range(len(self.SEQ))) - {5, 6})
        self.assertEqual([L.id for L in a.tree_order], [L.id for L in b.tree_order])
        self.assertEqual([(d.res, d.name, d.linker, len(d.moved)) for d in a.dofs],
                         [(d.res, d.name, d.linker, len(d.moved)) for d in b.dofs])

    def test_a_model_with_the_other_tree_builds_and_closes(self):
        # the model whose multiloop opens between B and C is a working model: it builds, and the loop left open
        # is closed by the same closure as any other
        from rnafold3d.fold import FoldModel
        from rnafold3d.loops import TorsionPrior, close_linker
        m = FoldModel(self.SEQ, _pairs_of(self.DBN), known=set(range(len(self.SEQ))) - set(self.C))
        rng = np.random.default_rng(3)
        m.set_loops_active(False)
        m.sample_torsions(rng)
        m.build()
        L = next(L for L in m.linkers if L.kind == 'closure' and L.body_a != L.body_b)
        rep = close_linker(m, L, rng, TorsionPrior(m.geom), attempts=30)
        self.assertIn('closed', rep)
        self.assertTrue(np.isfinite(m.xyz[m.present]).all())

    def test_the_engine_gives_the_template_to_the_model_and_the_switch_takes_it_away(self):
        from dataclasses import asdict
        from unittest import mock
        from rnafold3d import predict as PRED
        seen = []

        class Stop(Exception):
            pass

        def fake(seq, pairs, **kw):
            seen.append(kw.get('known'))
            raise Stop()
        hyp = {'id': 'ss1', 'pairs': _pairs_of(self.DBN), 'torsions': {r: [0.0] * 7 for r in range(20)}}
        for switch in (True, False):
            cfg = asdict(PredictConfig(template_tree=switch))
            with mock.patch.object(PRED, 'FoldModel', fake):
                out = PRED._run_trajectory({'sequence': self.SEQ, 'hypothesis': hyp, 'index': 0, 'seed': 1, 'config': cfg})
            self.assertEqual(out['status'], 'error')
        self.assertEqual(sorted(seen[0]), list(range(20)))
        self.assertIsNone(seen[1])
        self.assertTrue(PredictConfig().template_tree)
        # a hypothesis without a template never passes one
        free = {'id': 'ss2', 'pairs': _pairs_of(self.DBN)}
        with mock.patch.object(PRED, 'FoldModel', fake):
            PRED._run_trajectory({'sequence': self.SEQ, 'hypothesis': free, 'index': 0, 'seed': 1,
                                  'config': asdict(PredictConfig(template_tree=True))})
        self.assertIsNone(seen[2])


class TestTemplatePlacement(unittest.TestCase):
    """search.place_on_template: the helices of a template are placed one after the other when the fit of all
    torsions at once ends far from the template (engine 2.7.0)."""

    SEQ = 'GGGG' 'AAAAAAA' 'GGGGAAAACCCC' 'AA' 'GCGCAAAAGCGC' 'A' 'CCCC'     # a three-way junction
    DBN = '((((' '.......' '((((....))))' '..' '((((....))))' '.' '))))'

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = Path(cls.tmp.name)
        with open(d / 'q.dbn', 'w') as f:
            f.write(cls.DBN + '\n')
        cfg = PredictConfig(n_models=1, trajectories=2, seed=3, anneal_steps=300, workers=1, templates='off', motifs='off')
        cls.first = predict(cls.SEQ, d / 'first', dbn=cls.DBN, config=cfg, log=None)
        cls.model_file = d / 'first' / cls.first['conformers'][0]['files']['pdb']
        # for the runs: the hairpin with a bulge of TestTemplateModel, the engine's own first model as the template
        cls.small = 'GGGACUGACGAUCACGCAGUCUAU'
        one = predict(cls.small, d / 'small', config=cfg, log=None)
        cls.small_model = d / 'small' / one['conformers'][0]['files']['pdb']
        cls.dir = d

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def start(self, seed):
        """The model of the hypothesis with its template torsions, and the junction turned away from the template."""
        from rnafold3d.extmodel import hypothesis
        from rnafold3d.fold import FoldModel
        from rnafold3d.loops import TorsionPrior
        from rnafold3d.search import Scorer, ScoreWeights
        hy = hypothesis(self.SEQ, self.model_file)
        m = FoldModel(self.SEQ, hy['pairs'], explicit_loops=True, known=hy['torsions'])
        sc = Scorer(m, ScoreWeights(), TorsionPrior(m.geom), distance_restraints=hy['distance_restraints'])
        m.set_active_loops({L.id for L in m.loop_linkers if L.kind == 'closure' and L.n <= 4})
        rng = np.random.default_rng(seed)
        m.sample_torsions(rng)
        m.apply_torsions(hy['torsions'])
        m.build()
        tree = {L.id for L in m.tree_order}
        for k in m.active_dofs:                           # every torsion of the junction linkers, far from the template
            if m.dofs[k].linker in tree and m.dofs[k].name != 'chi' and len(m.dofs[k].moved):
                m.rotate(k, float(rng.uniform(60, 180)) * (1 if rng.random() < 0.5 else -1))
        sc.clash_scale = 0.3
        return m, sc, rng, hy

    def test_the_helices_are_put_back_where_the_template_has_them(self):
        from rnafold3d.search import place_on_template
        worst = 0.0
        for seed in (1, 2, 3):
            m, sc, rng, hy = self.start(seed)
            before = sc.distance_restraint_stats()['rms_deviation_A']
            rep = place_on_template(m, sc, rng, hy['torsions'])
            after = sc.distance_restraint_stats()['rms_deviation_A']
            self.assertGreater(before, 5.0)
            self.assertLess(after, 3.0)
            self.assertLess(after, 0.4 * before)
            self.assertEqual(rep['rms_before_A'], before)
            self.assertEqual(rep['rms_after_A'], after)
            self.assertGreaterEqual(rep['bodies'], 2)
            self.assertTrue(np.isfinite(m.xyz[m.present]).all())
            worst = max(worst, after)
        self.assertLess(worst, 3.0)

    def test_nothing_to_place_without_restraints(self):
        from rnafold3d.fold import FoldModel
        from rnafold3d.loops import TorsionPrior
        from rnafold3d.search import Scorer, ScoreWeights, place_on_template
        from rnafold3d.annotate import dotbracket_to_pairs
        pairs = [(i - 1, j - 1) for i, j in dotbracket_to_pairs(self.DBN)]
        m = FoldModel(self.SEQ, pairs)
        sc = Scorer(m, ScoreWeights(), TorsionPrior(m.geom))
        self.assertIsNone(place_on_template(m, sc, np.random.default_rng(0), ()))

    def run_with_a_failed_fit(self, name, **settings):
        """A run that follows the model; the first fit of every template trajectory is spoilt afterwards."""
        from unittest import mock
        from rnafold3d import predict as PRED
        real_run, real_fit = PRED._run_trajectory, PRED.fit_restraints
        got, state = [], {}

        def fit(model, scorer, **kw):
            out = real_fit(model, scorer, **kw)
            if state.get('first'):
                state['first'] = False
                rng = np.random.default_rng(5)
                tree = {L.id for L in model.tree_order}
                for k in model.active_dofs:
                    if model.dofs[k].linker in tree and model.dofs[k].name != 'chi' and len(model.dofs[k].moved):
                        model.rotate(k, float(rng.uniform(90, 180)))
            return out

        def run(job):
            state['first'] = bool(job['hypothesis'].get('torsions'))
            r = real_run(job)
            if job['hypothesis'].get('torsions'):
                got.append(r)
            return r
        cfg = PredictConfig(n_models=1, trajectories=2, seed=11, anneal_steps=300, workers=1, templates='off',
                            motifs='off', template_models=(str(self.small_model),), max_structures=1, **settings)
        with mock.patch.object(PRED, '_run_trajectory', run), mock.patch.object(PRED, 'fit_restraints', fit):
            man = predict(self.small, self.dir / name, config=cfg, log=None)
        self.assertTrue(got)
        return got, man

    def test_a_fit_that_ends_far_from_the_template_is_repeated_from_the_placement(self):
        got, _man = self.run_with_a_failed_fit('rescue', template_placement_above=2.0)
        placed = [r['placement'] for r in got if r.get('placement')]
        self.assertTrue(placed)
        for p in placed:
            self.assertGreater(p['fit_alone_A'], 2.0)
            self.assertLess(p['fit_after_A'], p['fit_alone_A'])
        val = json.loads((self.dir / 'rescue' / 'metadata' / 'validation.json').read_text())
        self.assertTrue(any('template_placement' in v for v in val.values()))

    def test_the_switch_and_the_limit(self):
        got, _man = self.run_with_a_failed_fit('off', template_placement='off', template_placement_above=2.0)
        self.assertFalse(any(r.get('placement') for r in got))
        got, _man = self.run_with_a_failed_fit('high', template_placement_above=500.0)      # never that far
        self.assertFalse(any(r.get('placement') for r in got))
        got, _man = self.run_with_a_failed_fit('always', template_placement='always')
        self.assertTrue(all(r.get('placement') for r in got))
        self.assertEqual(PredictConfig().template_placement, 'rescue')
        self.assertEqual(PredictConfig().template_placement_above, 10.0)


class TestMmcifWithoutLabelNumbers(unittest.TestCase):
    """A model relaxed with OpenMM (the standard postprocess of Nucleo, and common for AlphaFold 3 models) is
    written with label_seq_id '.' in every row and the residue numbers in auth_seq_id."""

    COLS = ('group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id',
            'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy',
            'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num')

    def cif(self, rows):
        return '\n'.join(['data_openmm', '#', 'loop_'] + [f'_atom_site.{c}' for c in self.COLS] + rows + ['#']) + '\n'

    def rows(self, residues, label_numbers):
        out, k = [], 1
        for i, (base, atoms) in enumerate(residues, 1):
            for nm, xyz in atoms.items():
                q = f'"{nm}"' if "'" in nm else nm
                out.append(f"ATOM {k} {nm[0]} {q} . {base} Axp . {i if label_numbers else '.'} ? {xyz[0]:.3f} {xyz[1]:.3f} "
                           f"{xyz[2]:.3f} 1 0 {i + 10} A 1")
                k += 1
        return out

    def residues(self):
        # a few atoms per nucleotide are enough for the reader
        return [(b, {"C4'": (float(i), 0.0, 0.0), "C1'": (float(i), 1.5, 0.0), 'P': (float(i), -1.5, 0.0)})
                for i, b in enumerate('GGCACC')]

    def test_residue_numbers_are_taken_from_the_author_column(self):
        from rnafold3d.structure_io import read_structure
        res = self.residues()
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / 'relaxed.cif'
            f.write_text(self.cif(self.rows(res, label_numbers=False)))
            chains, _meta = read_structure(f)
        self.assertEqual(len(chains), 1)
        ch = next(iter(chains.values()))
        self.assertEqual(ch.sequence, ''.join(b for b, _a in res))
        self.assertEqual([r.auth_seq_id for r in ch.residues], [str(i + 11) for i in range(len(res))])

    def test_a_ligand_without_label_number_stays_a_ligand(self):
        from rnafold3d.structure_io import read_structure
        res = self.residues()
        rows = self.rows(res, label_numbers=True)
        rows.append('HETATM 9000 MG MG . MG B . . ? 1.0 2.0 3.0 1 0 201 B 1')
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / 'entry.cif'
            f.write_text(self.cif(rows))
            chains, _meta = read_structure(f)
        self.assertEqual(len(chains), 1)
        self.assertEqual(next(iter(chains.values())).sequence, ''.join(b for b, _a in res))


@unittest.skipUnless(T.LIBRARY_FILE.exists(), 'template library not installed')
class TestDatedSupplement(unittest.TestCase):
    """Earlier-released members of a class stand in for the library chain only when a cutoff date removes it."""

    @classmethod
    def setUpClass(cls):
        B = builder()
        cls.lib0 = T.Library()
        # a class whose only library chain was released late enough to leave room for an earlier member
        cls.k = next(k for k, m in enumerate(cls.lib0.meta)
                     if m['rank'] == 0 and m['release'] > '2024-06-01' and 30 <= m['length'] <= 80
                     and sum(c == m['class'] for c in cls.lib0.class_of) == 1)
        m = cls.lib0.meta[cls.k]
        cls.cls_id, cls.rep_release = m['class'], m['release']
        n = 24
        rng = np.random.default_rng(1)
        xyz = np.cumsum(rng.normal(0, 3.0, (n, 1, 3)), axis=0) + rng.normal(0, 1.0, (n, 7, 3))
        origin = xyz[:, 1].mean(axis=0)
        q = np.round((xyz - origin) * B.SCALE).astype(np.int16)
        tor = np.round(rng.uniform(-180, 180, (n, 7)) * 100).astype(np.int16)
        info = {'schema': 'rnafold3d.templates/1', 'created': '2026-12-11', 'source': 'test', 'atoms': list(B.ATOMS),
                'scale_per_angstrom': B.SCALE, 'missing': B.MISSING, 'min_observed': B.MIN_LEN,
                'torsions': ['alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'chi'],
                'chains': [{'pdb': '0TST', 'model': '1', 'chain': 'A', 'class': cls.cls_id, 'rank': 3,
                            'release': '2024-06-01', 'method': 'X-RAY DIFFRACTION', 'resolution': 2.0, 'title': 'test',
                            'length': n, 'observed': n, 'n_pairs': 1, 'dated': True}]}
        cls.tmp = tempfile.TemporaryDirectory()
        cls.path = Path(cls.tmp.name) / 'dated.npz'
        cls.seq = 'GGGAAACCCGGGAAACCCGGGAAA'
        B.save(cls.path, cls.seq, [0, n], q, tor, [(0, 8)], [origin.astype(np.float32)], info)
        cls.xyz = xyz
        cls.lib = T.Library().extend(T.Library(cls.path))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_chain_is_appended_intact(self):
        k = self.lib.n_chains - 1
        self.assertEqual(self.lib.n_chains, self.lib0.n_chains + 1)
        self.assertEqual(self.lib.chain_seq(k), self.seq)
        self.assertEqual(self.lib.chain_pairs(k), [(0, 8)])
        self.assertLess(float(np.abs(self.lib.chain_xyz(k) - self.xyz[:, 1]).max()), 0.06)
        self.assertTrue(self.lib.meta[k]['dated'])
        # the chains of the library are where they were
        j = self.lib0.n_chains - 1
        self.assertEqual(self.lib.chain_seq(j), self.lib0.chain_seq(j))
        self.assertEqual(self.lib.chain_pairs(j), self.lib0.chain_pairs(j))
        np.testing.assert_array_equal(self.lib.chain_xyz(j), self.lib0.chain_xyz(j))

    def test_without_a_cutoff_the_library_is_as_before(self):
        ok = self.lib.allowed()
        self.assertFalse(ok[-1])
        np.testing.assert_array_equal(ok[:-1], self.lib0.allowed())
        self.assertEqual(self.lib.n_db, self.lib0.n_db)             # E-values of hits do not move
        self.assertEqual(self.lib0.n_db, int(self.lib0.off[-1]))

    def test_under_a_cutoff_it_stands_in_for_the_later_chain(self):
        between = '2024-06-15'
        self.assertLess(between, self.rep_release)
        ok = self.lib.allowed(between)
        self.assertTrue(ok[-1])
        self.assertFalse(ok[self.k])
        np.testing.assert_array_equal(ok[:-1], self.lib0.allowed(between))

    def test_not_when_the_better_chain_is_allowed_or_it_is_too_late_itself(self):
        self.assertFalse(self.lib.allowed('2099-01-01')[-1])        # the representative is allowed
        self.assertTrue(self.lib.allowed('2099-01-01')[self.k])
        self.assertFalse(self.lib.allowed('2024-01-01')[-1])        # released after this cutoff
        self.assertFalse(self.lib.allowed('2024-06-15', exclude=('0TST',))[-1])

    def test_the_search_finds_it_only_under_the_cutoff(self):
        scan = T.sw_scan(self.seq, self.lib)
        with_cut = T.search(self.seq, self.lib, cutoff='2024-06-15', scan=scan)
        without = T.search(self.seq, self.lib, scan=scan)
        self.assertIn('0TST', [h['pdb'] for h in with_cut])
        self.assertNotIn('0TST', [h['pdb'] for h in without])

    def test_version_and_environment_variable(self):
        self.assertIn('earlier class members', self.lib.version)
        self.assertNotIn('earlier', self.lib0.version)
        old = os.environ.get(T.SUPPLEMENT_ENV)
        try:
            os.environ[T.SUPPLEMENT_ENV] = str(self.path)
            T.load_library.cache_clear()
            self.assertEqual(T.load_library().n_chains, self.lib0.n_chains + 1)
            os.environ[T.SUPPLEMENT_ENV] = str(self.path) + '.missing'
            T.load_library.cache_clear()
            with self.assertRaises(FileNotFoundError):
                T.load_library()
        finally:
            if old is None:
                os.environ.pop(T.SUPPLEMENT_ENV, None)
            else:
                os.environ[T.SUPPLEMENT_ENV] = old
            T.load_library.cache_clear()
        self.assertEqual(T.load_library().n_chains, self.lib0.n_chains)

    def test_members_chosen_for_the_supplement(self):
        B = builder()
        classes = [{'id': 'c1', 'rep': 'AAAA|1|A', 'members': ['AAAA|1|A', 'BBBB|1|A', 'CCCC|1|A', 'DDDD|1|A']},
                   {'id': 'c2', 'rep': 'EEEE|1|A', 'members': ['EEEE|1|A', 'FFFF|1|A']},
                   {'id': 'c3', 'rep': 'GGGG|1|A', 'members': ['GGGG|1|A', 'HHHH|1|A']}]
        dates = {'AAAA': {'release': '2026-01-01'}, 'BBBB': {'release': '2025-01-01'}, 'CCCC': {'release': '2025-06-01'},
                 'DDDD': {'release': '2024-01-01'}, 'EEEE': {'release': '2020-01-01'}, 'FFFF': {'release': '2021-01-01'},
                 'GGGG': {'release': '2026-01-01'}, 'HHHH': {'release': '2025-01-01'}}
        have = {('AAAA', 'A'), ('EEEE', 'A')}                       # c3 is not in the library at all
        got = B.dated_members(classes, dates, have)
        # c1: DDDD was the best member until BBBB came; CCCC never was; c2: the representative is the earliest
        self.assertEqual([(c, m) for c, _d, _k, m in got], [('c1', 'DDDD|1|A'), ('c1', 'BBBB|1|A')])


class TestFamilyAlignmentText(unittest.TestCase):
    """family.py: what is read from the output of Infernal (no program is run here)."""

    def test_consensus_positions_skip_inserts_and_local_ends(self):
        from rnafold3d.family import consensus_map, join
        #       consensus:  0 1 . 2 ~ ~ 3 4       ('.' insert column, '~' columns of a local end)
        rf = 'Gc.A~~uC'
        q = 'GCaA--UC'          # one inserted residue
        t = 'G--AuuU-'          # two residues in the local end, last consensus position missing
        mq, mt = consensus_map(q, rf, 10), consensus_map(t, rf, 0)
        self.assertEqual(mq, {0: 10, 1: 11, 2: 13, 3: 14, 4: 15})
        self.assertEqual(mt, {0: 0, 2: 1, 3: 4})
        self.assertEqual(join(mq, mt), [(10, 0), (13, 1), (14, 4)])

    def test_the_number_of_local_end_columns_does_not_matter(self):
        from rnafold3d.family import consensus_map
        a = consensus_map('GCAUC', 'GcAuC', 0)
        b = consensus_map('GCAaaaaUC', 'GcA~~~~uC', 0)
        self.assertEqual(sorted(a), sorted(b))
        self.assertEqual(b[3], 7)

    def test_stockholm_blocks_are_joined(self):
        from rnafold3d.family import stockholm_rows
        text = ('# STOCKHOLM 1.0\n\nq   GC-A\n#=GR q PP 99.9\nt   GCUA\n#=GC SS_cons <<>>\n#=GC RF Gc.A\n\n'
                'q   UU\nt   U-\n#=GC RF uu\n//\n')
        rows, rf = stockholm_rows(text)
        self.assertEqual(rows, {'q': 'GC-AUU', 't': 'GCUAU-'})
        self.assertEqual(rf, 'Gc.Auu')

    def test_tables(self):
        from rnafold3d.family import parse_scan_table, parse_search_table
        scan = ('#idx target name accession query name accession clan name mdl mdl from mdl to seq from seq to strand\n'
                '1    Glycine  RF00504   q  -  -  cm  1  94  5  96  +  no  1  0.50  0.0  70.2  4.4e-14  !  *  -  -  -\n'
                '2    Other    RF99999   q  -  -  cm  1  50  5  60  +  no  1  0.50  0.0  20.2  1e-3     !  =  1  0.9  0.9\n')
        rows = parse_scan_table(scan)
        self.assertEqual((rows[0]['family'], rows[0]['accession'], rows[0]['seq_from'], rows[0]['seq_to'], rows[0]['olp']),
                         ('Glycine', 'RF00504', 5, 96, '*'))
        self.assertEqual(rows[1]['olp'], '=')
        search = '#target name\n17   -   Glycine  RF00504  cm  1  94  3  88  +  no  1  0.48  0.0  66.1  2.1e-15  !  -\n'
        self.assertEqual(parse_search_table(search)[0], {'target': '17', 'seq_from': 3, 'seq_to': 88, 'strand': '+',
                                                         'score': 66.1, 'evalue': 2.1e-15})

    def test_structure_row_with_pseudoknot_letters(self):
        from rnafold3d.family import structure_columns, stockholm_gc
        #      0123456789012345678
        ss = '<<<.AA.(-)..>>>,aa:'
        nested, crossing = structure_columns(ss)
        self.assertEqual(nested, [(0, 14), (1, 13), (2, 12), (7, 9)])
        self.assertEqual(crossing, [(4, 17), (5, 16)])
        self.assertEqual(structure_columns('..>>..a..'), ([], []))          # closing symbols without a partner
        text = '# STOCKHOLM 1.0\nq  GCA\n#=GC SS_cons <.>\n#=GC RF GcA\n\nq  UU\n#=GC SS_cons Aa\n#=GC RF uu\n//\n'
        self.assertEqual(stockholm_gc(text, 'SS_cons'), '<.>Aa')
        self.assertEqual(stockholm_gc(text, 'SS'), '')

    def test_seed_alignment_of_one_family_and_the_day_a_model_was_built(self):
        import gzip
        from rnafold3d.family import seed_alignment, model_built
        one = '# STOCKHOLM 1.0\n#=GF AC   RF00001\nx  GCA\n#=GC SS_cons <.>\n//\n'
        two = '# STOCKHOLM 1.0\n#=GF AC   RF00002\ny  GGCC\n#=GC SS_cons AAaa\n//\n'
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(seed_alignment(tmp, 'RF00002'))                 # no seed file: no pseudoknots, no error
            with gzip.open(Path(tmp) / 'Rfam.seed.gz', 'wt') as f:
                f.write(one + two)
            self.assertEqual(seed_alignment(tmp, 'RF00002'), two)
            self.assertEqual(seed_alignment(tmp, 'RF00001'), one)
            self.assertIsNone(seed_alignment(tmp, 'RF09999'))
        self.assertEqual(model_built('NAME  x\nDATE     Fri Jul  5 02:05:39 2024\nCOM  y\n'), '2024-07-05')
        self.assertEqual(model_built('NAME  x\n'), '')

    @unittest.skipUnless(HAVE_VIENNA, 'ViennaRNA is not installed')
    def test_the_rest_of_the_chain_is_folded_around_given_pairs(self):
        from rnafold3d.family import complete_structure
        seq = 'GGGGAAAACCCCAAAAGGGCGAAAGCCC'
        given = [(0, 11), (1, 10)]
        full = complete_structure(seq, given)
        self.assertTrue(set(given) <= set(full))
        self.assertTrue(any(i >= 16 for i, _j in full))                      # the second hairpin is found as well
        self.assertEqual(complete_structure('GGGGAAAACCCC', [(0, 11)])[0], (0, 11))
        free = complete_structure(seq, given, unpaired=range(16, 28))        # residues kept for a pseudoknot stay free
        self.assertFalse(any(i >= 16 or j >= 16 for i, j in free))

    def test_missing_programs_are_named_and_a_run_goes_on(self):
        from rnafold3d import family as FAM
        old = {k: os.environ.get(k) for k in (FAM.INFERNAL_ENV, FAM.RFAM_ENV, 'PATH')}
        try:
            os.environ[FAM.INFERNAL_ENV] = '/nonexistent/infernal'
            os.environ['PATH'] = '/nonexistent'
            with self.assertRaises(FAM.FamilyError) as cm:
                FAM.locate()
            self.assertIn('cmscan', str(cm.exception))
            self.assertFalse(FAM.available())
        finally:
            for k, v in old.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v


@unittest.skipUnless(T.LIBRARY_FILE.exists(), 'template library not installed')
class TestGivenAlignments(unittest.TestCase):
    """predict.given_alignments: an alignment from another aligner beside the hits of the built-in search."""

    @classmethod
    def setUpClass(cls):
        from rnafold3d.predict import given_alignments
        cls.given = staticmethod(given_alignments)
        cls.lib = T.load_library()
        # a tRNA of the library, mutated in a third of its unpaired positions and in its pairs (still pairing):
        # a relative that sequence alone does not find
        cls.k = next(k for k, m in enumerate(cls.lib.meta)
                     if 74 <= m['length'] <= 77 and 'TRNA' in m['title'].upper() and len(cls.lib.chain_pairs(k)) >= 18
                     and not set(cls.lib.chain_seq(k)) - set('ACGU') and not np.isnan(cls.lib.chain_xyz(k)).any())
        seq = list(cls.lib.chain_seq(cls.k))
        rng = np.random.default_rng(5)
        swap = {'GC': 'AU', 'CG': 'UA', 'AU': 'GC', 'UA': 'CG', 'GU': 'AU', 'UG': 'UA'}
        for i, j in cls.lib.chain_pairs(cls.k):
            if rng.random() < 0.7 and seq[i] + seq[j] in swap:
                seq[i], seq[j] = swap[seq[i] + seq[j]]
        paired = {x for p in cls.lib.chain_pairs(cls.k) for x in p}
        for i in range(len(seq)):
            if i not in paired and rng.random() < 0.5:
                seq[i] = 'ACGU'[(('ACGU'.index(seq[i])) + 1 + int(rng.integers(0, 3))) % 4]
        cls.query = ''.join(seq)
        cls.meta = cls.lib.meta[cls.k]
        cls.aln = [(i, i) for i in range(len(seq))]

    def cfg(self, **kw):
        return PredictConfig(template_alignments=({'pdb': self.meta['pdb'], 'chain': self.meta['chain'], 'aligned': self.aln,
                                                   'source': 'test'},), **kw)

    def test_a_given_alignment_becomes_a_hit(self):
        notes = []
        hits = self.given(self.query, self.cfg(), self.lib, [], notes.append)
        self.assertEqual(len(hits), 1)
        h = hits[0]
        self.assertEqual((h['pdb'], h['chain']), (self.meta['pdb'], self.meta['chain']))
        self.assertEqual(h['coverage'], 1.0)
        self.assertEqual(h['pairs_compatible'], h['pairs_mapped'])
        self.assertTrue(h['found_by'].startswith('alignment given'))
        hy = T.hypothesis(self.query, h, self.lib)
        self.assertGreaterEqual(len(hy['pairs']), 18)

    def test_not_used_beside_a_close_template(self):
        close = {'pdb': 'XXXX', 'chain': 'A', 'identity': 0.95, 'coverage': 1.0, 'class': 'other', 'chain_index': self.k,
                 'aligned': self.aln}
        notes = []
        hits = self.given(self.query, self.cfg(), self.lib, [close], notes.append)
        self.assertEqual(hits, [close])
        self.assertIn('not used', notes[0])
        always = self.given(self.query, self.cfg(template_alignments_below=1.01), self.lib, [dict(close)], notes.append)
        self.assertEqual(len(always), 2)

    def test_an_alignment_can_carry_its_own_limit(self):
        # a remote template of the built-in search (60% identity): the general limit (0.7) lets a given alignment
        # in; one that carries 'below': 0.0 (the family profiles) is used only when the search found nothing
        remote = {'pdb': 'XXXX', 'chain': 'A', 'identity': 0.6, 'coverage': 1.0, 'class': 'other', 'chain_index': self.k,
                  'aligned': self.aln}
        g = {'pdb': self.meta['pdb'], 'chain': self.meta['chain'], 'aligned': self.aln, 'source': 'test'}
        strict = PredictConfig(template_alignments=({**g, 'below': 0.0},))
        notes = []
        self.assertEqual(self.given(self.query, strict, self.lib, [remote], notes.append), [remote])
        self.assertIn('not used', notes[0])
        self.assertEqual(len(self.given(self.query, strict, self.lib, [], notes.append)), 1)
        self.assertEqual(len(self.given(self.query, self.cfg(), self.lib, [dict(remote)], notes.append)), 2)
        # two alignments with different limits: only the one whose limit allows it is tried
        other = next(m for k, m in enumerate(self.lib.meta) if k != self.k and m['class'] != self.meta['class'])
        both = PredictConfig(template_alignments=({**g, 'below': 0.0},
                                                  {'pdb': other['pdb'], 'chain': other['chain'], 'aligned': self.aln[:3],
                                                   'source': 'test'}))
        notes = []
        self.given(self.query, both, self.lib, [dict(remote)], notes.append)
        self.assertIn('1 alignment(s) from the family or from outside not used', notes[0])
        self.assertIn(f"{other['pdb']}_{other['chain']}", notes[1])             # the second one was looked at

    def test_an_alignment_can_ask_for_more_coverage(self):
        # two fifths of the sequence (the acceptor stem with both strands and the D arm, eleven pairs): enough for
        # the general limit; an alignment that carries 'min_coverage' (the family profiles: 0.6) is refused
        outer = sorted(self.lib.chain_pairs(self.k))[:11]
        keep = set(range(max(i for i, _j in outer) + 5)) | {x for p in outer for x in p}
        self.assertTrue(0.32 < len(keep) / len(self.aln) < 0.44)
        part = {'pdb': self.meta['pdb'], 'chain': self.meta['chain'], 'aligned': [(i, i) for i in sorted(keep)],
                'source': 'test'}
        notes = []
        self.assertEqual(len(self.given(self.query, PredictConfig(template_alignments=(part,)), self.lib, [], notes.append)), 1)
        strict = PredictConfig(template_alignments=({**part, 'min_coverage': 0.6},))
        self.assertEqual(self.given(self.query, strict, self.lib, [], notes.append), [])
        self.assertIn('not used', notes[0])
        whole = PredictConfig(template_alignments=({**self.cfg().template_alignments[0], 'min_coverage': 0.6},))
        self.assertEqual(len(self.given(self.query, whole, self.lib, [], notes.append)), 1)

    def test_a_template_released_after_the_cutoff_is_not_used(self):
        early = self.cfg(template_cutoff='1990-01-01')
        self.assertEqual(self.given(self.query, early, self.lib, [], lambda _m: None), [])

    def test_an_alignment_that_says_little_is_refused(self):
        notes = []
        cfg = PredictConfig(template_alignments=({'pdb': self.meta['pdb'], 'chain': self.meta['chain'],
                                                  'aligned': self.aln[:12], 'source': 'test'},))
        self.assertEqual(self.given(self.query, cfg, self.lib, [], notes.append), [])
        self.assertIn('not used', notes[0])

    def test_joined_with_the_alignment_of_the_built_in_search(self):
        # the given alignment covers the first half; the built-in hit of the same chain covers everything
        own = T._hit(self.query, self.lib, self.k, 0, self.aln, 1.0, 'sequence + structure')
        own['identity'] = 0.6
        own['rearranged'] = 0
        half = len(self.aln) // 2
        cfg = PredictConfig(template_alignments=({'pdb': self.meta['pdb'], 'chain': self.meta['chain'],
                                                  'aligned': self.aln[:half], 'source': 'test'},))
        hits = self.given(self.query, cfg, self.lib, [own], lambda _m: None)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]['coverage'], 1.0)
        # a built-in residue that would break the order of the given alignment is left out
        own2 = dict(own, aligned=[(0, 5)] + self.aln[half:])
        hits2 = self.given(self.query, cfg, self.lib, [own2], lambda _m: None)
        self.assertNotIn((0, 5), hits2[0]['aligned'])
        self.assertIn((0, 0), hits2[0]['aligned'])


def _infernal_ready():
    from rnafold3d import family as FAM
    return FAM.available()


@unittest.skipUnless(T.LIBRARY_FILE.exists() and _infernal_ready(), 'Infernal or Rfam not installed')
class TestFamilyBridge(unittest.TestCase):
    """The whole path with Infernal: a tRNA that sequence search does not find is aligned through its family."""

    def test_trna_is_found_through_its_family(self):
        from rnafold3d.family import Bridge
        lib = T.load_library()
        # yeast tRNA-Phe, a classic; its own entries are excluded below
        seq = 'GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA'
        with tempfile.TemporaryDirectory() as d:
            aln, fams = Bridge(lib, cache=d).alignments(seq, cutoff='2015-01-01')
        self.assertTrue(any(f['accession'] == 'RF00005' for f in fams))
        self.assertGreaterEqual(len(aln), 3)
        for x in aln:
            self.assertLess(x['release'], '2015-01-01')
            self.assertGreater(x['coverage'], 0.8)
            qs = [q for q, _t in x['aligned']]
            ts = [t for _q, t in x['aligned']]
            self.assertEqual(qs, sorted(qs))
            self.assertEqual(ts, sorted(ts))
        self.assertEqual(len({x['class'] for x in aln}), len(aln))

    def test_the_family_structure_is_laid_onto_the_query(self):
        from rnafold3d.family import Bridge
        # a raiA RNA (PDB 9E75): the family's seed alignment marks two pseudoknots
        seq = ('GGUAAGGUCAUGUUCGUGGUUGAAAGUCCAAGCCAGCUACGGGCAAAGGGAUCCACGUAAGCUGCUGCGGAGACGGCAGUGAUCAUGGCGUAGCUUAGAAGUAAGUCCUC'
               'CGGGAAACUCGGGUUAAGGCAAGUGUGGGGUCAAAAACCAGGUCGAGUGGCCUUG')
        with tempfile.TemporaryDirectory() as d:
            br = Bridge(None, cache=d)
            c = br.consensus(seq)
            self.assertIsNone(br.consensus('GGGAAACUUCGGUUUCCC' * 3, hits=[]))
        self.assertEqual(c['accession'], 'RF03072')
        self.assertRegex(c['built'], r'^20\d\d-\d\d-\d\d$')
        self.assertGreater(c['coverage'], 0.9)
        self.assertGreaterEqual(len(c['nested']), 30)
        can = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}
        for i, j in c['nested'] + c['crossing']:
            self.assertIn(seq[i] + seq[j], can)
            self.assertGreater(j - i, 3)
        for (i, j) in c['nested']:                                           # nested among themselves
            for (k, l) in c['nested']:
                self.assertFalse(i < k < j < l)
        if c['families'][0]['pseudoknots_from_seed']:                        # only with Rfam.seed beside Rfam.cm
            self.assertTrue(c['crossing'])
            self.assertTrue(any(i < k < j < l or k < i < l < j for i, j in c['crossing'] for k, l in c['nested']))


def _toy_family(seed=5):
    """A seed alignment of a made-up family: two hairpins whose stems vary by compensating changes, a conserved
    linker and conserved loops; one row has a deletion, one an insertion. Returns (rows, SS_cons, a member that
    is not in the alignment)."""
    import random
    rng = random.Random(seed)
    comp = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}

    def member():
        s1 = ''.join(rng.choice('GC') if k < 2 else rng.choice('ACGU') for k in range(7))
        s2 = ''.join(rng.choice('GC') if k < 2 else rng.choice('ACGU') for k in range(6))
        r1 = ''.join(comp[c] for c in reversed(s1))
        r2 = ''.join(comp[c] for c in reversed(s2))
        return s1 + 'GAAAUC' + r1 + 'AUACGAUA' + s2 + 'UUCGAG' + r2 + 'ACCA'
    rows = {f's{k}': member() for k in range(14)}
    ss = '<<<<<<<......>>>>>>>........<<<<<<......>>>>>>....'
    width = len(ss)
    rows['s3'] = rows['s3'][:22] + '-' + rows['s3'][23:]                       # a deletion in the linker
    ins = {k: v[:24] + ('gg' if k == 's5' else '..') + v[24:] for k, v in rows.items()}   # an insertion after column 23
    ss = ss[:24] + '..' + ss[24:]
    assert all(len(v) == width + 2 for v in ins.values())
    return ins, ss, member()


class TestFamilyProfiles(unittest.TestCase):
    """profiles.py: a family profile made from a seed alignment, the scan, the alignment and the rule (no data file)."""

    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location('build_family_profiles', ROOT / 'tools' / 'build_family_profiles.py')
        cls.tool = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.tool)
        from rnafold3d.profiles import Profiles
        rows, ss, cls.member = _toy_family()
        cls.P1 = cls.tool.family_arrays(rows, ss)
        rows2, ss2, cls.other = _toy_family(seed=99)
        decoy = {k: v[::-1] for k, v in rows2.items()}                         # another family: the rows reversed
        cls.P2 = cls.tool.family_arrays(decoy, ss2[::-1].replace('<', '?').replace('>', '<').replace('?', '>'))
        cls.set = Profiles(arrays=cls.tool.pack([('RFX0001', 'toy', cls.P1), ('RFX0002', 'yot', cls.P2)], 'test'))

    def test_consensus_columns_and_structure(self):
        P = self.P1
        self.assertEqual(len(P['Dc']), 50)                                    # the two insert columns are not consensus
        self.assertEqual(len(P['pairs']), 13)
        self.assertEqual(sorted(P['pairs'])[0], (0, 19))
        self.assertEqual(list(P['state'][:7]), [0] * 7)
        self.assertEqual(list(P['state'][13:20]), [1] * 7)
        self.assertEqual(int(P['state'][8]), 2)

    def test_scores_follow_the_alignment(self):
        P = self.P1
        loop = P['S'][7:13]                                                   # the conserved loop GAAAUC
        want = [2, 0, 0, 0, 3, 1]
        self.assertEqual([int(r.argmax()) for r in loop], want)
        self.assertTrue(all(r.max() > 1.5 for r in loop))
        self.assertTrue(all(np.sort(r)[-2] < -1.0 for r in loop))
        self.assertLess(abs(float(P['S'][4].max())), 1.2)                     # a stem position that varies says little
        self.assertLess(P['Dc'][22], P['Dc'][8])                              # the column one row lacks is cheaper to skip
        self.assertLess(P['Io'][23], P['Io'][8])                              # and an insertion is cheaper where one row has it

    def test_a_member_is_found_and_aligned(self):
        bits = self.set.scan(self.member)
        self.assertGreater(bits[0], 30.0)
        self.assertGreater(bits[0], bits[1] + 15.0)
        a = self.set.assign(self.member)
        self.assertEqual(a['family'], 0)
        self.assertEqual(a['map'], {c: c for c in range(50)})
        self.assertEqual(a['pairs'], (13, 13))

    def test_an_insertion_and_a_fragment(self):
        longer = self.member[:24] + 'CACA' + self.member[24:]
        a = self.set.assign(longer)
        self.assertEqual(a['family'], 0)
        self.assertEqual(a['map'][23], 23)
        self.assertEqual(a['map'][24], 28)
        self.assertEqual(a['map'][49], 53)
        part = 'GG' + self.member[:40]                                         # a leader, the first hairpin, half of the second
        a = self.set.assign(part)
        self.assertEqual(a['family'], 0)
        self.assertEqual((a['map'][0], a['map'][23], len(a['map'])), (2, 25, 40))
        self.assertEqual(a['pairs'], (7, 7))
        self.assertIsNone(self.set.assign('GG' + self.member[:26]))            # one hairpin alone scores too little

    def test_other_sequences_are_not_taken(self):
        import random
        rng = random.Random(1)
        for _ in range(20):
            s = list(self.member)
            rng.shuffle(s)
            self.assertIsNone(self.set.assign(''.join(s)))
        # the sequence of the family with one stem unable to pair: the score may pass, the pairs do not
        broken = self.member[:13] + 'A' * 7 + self.member[20:28] + 'A' * 6 + self.member[34:]
        self.assertIsNone(self.set.assign(broken))

    def test_repeats_are_left_out_and_a_member_stands_out_from_its_shuffles(self):
        from rnafold3d.profiles import complexity, MIN_COMPLEXITY, MIN_Z
        self.assertLess(complexity('AU' * 30), 0.1)
        self.assertLess(complexity('C' * 70), 0.1)
        self.assertGreater(complexity(self.member), MIN_COMPLEXITY)
        self.assertIsNone(self.set.assign('AU' * 30))
        self.assertIsNone(self.set.assign('C' * 70))
        bits = float(self.set.scan(self.member)[0])
        z = self.set.zscore(self.member, 0, bits)
        self.assertGreater(z, MIN_Z)
        self.assertEqual(z, self.set.zscore(self.member, 0, bits))            # the same shuffles every time

    def test_a_shifted_helix_is_moved_back(self):
        from rnafold3d.profiles import shift_helices
        seq = self.member
        mp = {c: c for c in range(50)}
        for c in range(13, 20):
            mp[c] = c + 1                                                      # the 3' strand of the first stem, one too far
        mp.pop(20)
        fixed = shift_helices(seq, mp, self.set.pairs[0])
        self.assertEqual([fixed[c] for c in range(13, 20)], list(range(13, 20)))

    def test_two_chains_of_a_family_are_aligned_through_the_columns(self):
        class Lib:                                                            # the part of templates.Library that is used
            version, n_chains, supplement_path = 'toy library', 2, None
            meta = [{'pdb': '1AAA', 'chain': 'A', 'class': 'c1', 'release': '2020-01-01'},
                    {'pdb': '2BBB', 'chain': 'B', 'class': 'c2', 'release': '2024-01-01'}]
            seqs = [self.other, self.other[:24] + 'CACA' + self.other[24:]]

            def chain_seq(self_, k):
                return self_.seqs[k]

            def allowed(self_, cutoff=None, exclude=()):
                return np.array([(not cutoff or m['release'] < cutoff) and m['pdb'] not in exclude for m in self_.meta])
        lib = Lib()
        P = self.set
        maps = {k: P.assign(lib.seqs[k]) for k in range(2)}
        P.chain_ids = ['1AAA_A', '2BBB_B']
        P.chain_family = np.array([maps[k]['family'] for k in range(2)])
        cols = [sorted(maps[k]['map']) for k in range(2)]
        P.chain_off = np.array([0, len(cols[0]), len(cols[0]) + len(cols[1])])
        P.chain_cols = np.array(cols[0] + cols[1])
        P.chain_res = np.array([maps[0]['map'][c] for c in cols[0]] + [maps[1]['map'][c] for c in cols[1]])
        P._lib_maps = {}
        alns, fams = P.alignments(self.member, lib)
        self.assertEqual(fams[0]['accession'], 'RFX0001')
        self.assertEqual([(x['pdb'], x['chain']) for x in alns], [('1AAA', 'A'), ('2BBB', 'B')])
        self.assertEqual(alns[0]['aligned'], [(c, c) for c in range(50)])
        self.assertIn((30, 34), alns[1]['aligned'])                           # behind the insertion of the second chain
        self.assertEqual(alns[0]['coverage'], 1.0)
        self.assertTrue(alns[0]['source'].startswith('family profile RFX0001'))
        only_early, _f = P.alignments(self.member, lib, cutoff='2022-01-01')
        self.assertEqual([x['pdb'] for x in only_early], ['1AAA'])
        none, _f = P.alignments(self.member, lib, exclude=('1AAA', '2BBB'))
        self.assertEqual(none, [])
        # a map made for another sequence than the chain now has (the library was rebuilt) is not used
        from rnafold3d.profiles import sequence_checksum
        P.chain_crc = np.array([sequence_checksum(lib.seqs[0]), sequence_checksum(lib.seqs[1]) + 1])
        P._lib_maps = {}
        alns, _f = P.alignments(self.member, lib)
        self.assertEqual([x['pdb'] for x in alns], ['1AAA'])
        P.chain_crc = None

    def test_option_is_known_to_the_engine_and_the_command_line(self):
        cli = (ROOT / 'src' / 'rnafold3d' / 'cli.py').read_text(encoding='utf-8')
        self.assertIn("choices=('auto', 'profiles', 'infernal', 'off')", cli)
        from rnafold3d.predict import _family_alignments
        meta = {}
        self.assertEqual(_family_alignments('GGGAAACCC', PredictConfig(family='off'), None, lambda m: None, meta), ())
        self.assertEqual(meta, {})


class TestFamilyProfilesInstalled(unittest.TestCase):
    """The family profiles come with the engine and are on by default."""

    def test_the_data_file_is_there_and_the_option_is_on(self):
        from unittest import mock
        from rnafold3d import profiles as PR
        self.assertEqual(PredictConfig().family, 'profiles')
        with mock.patch.dict(os.environ):
            os.environ.pop(PR.PROFILES_ENV, None)
            self.assertTrue(PR.data_file().exists(), PR.data_file())
            prs = PR.load()
        self.assertIsNotNone(prs)
        self.assertIn('Rfam', prs.version)
        self.assertIn('CC0', prs.version)

    def test_a_riboswitch_without_a_template_gets_one_through_its_family(self):
        # the yjdF riboswitch of the library (9EBV), searched as it was on the day before its release: the built-in
        # search finds nothing, the profiles find the family and its earlier structure, and it covers the sequence
        from unittest import mock
        from rnafold3d import predict as PRED, profiles as PR
        lib = T.load_library()
        k = next((k for k, m in enumerate(lib.meta) if m['pdb'] == '9EBV' and m['chain'] == 'A'), None)
        if k is None:
            self.skipTest('9EBV_A is not in this library')
        seq, m = lib.chain_seq(k), lib.meta[k]
        cfg = PredictConfig(template_cutoff=m['release'], template_exclude=(m['pdb'],))
        said, meta = [], {}
        with mock.patch.dict(os.environ):
            os.environ.pop(PR.PROFILES_ENV, None)
            given = PRED._family_alignments(seq, cfg, lib, said.append, meta)
        self.assertEqual(meta['family']['methods'], ['profiles'])
        self.assertEqual(meta['family']['families'][0]['accession'], 'RF01764')
        self.assertTrue(all(g['below'] == 0.0 and g['min_coverage'] == 0.6 for g in given))
        from dataclasses import replace
        hits = PRED.given_alignments(seq, replace(cfg, template_alignments=given), lib, [], said.append)
        self.assertEqual([(h['pdb'], h['chain']) for h in hits], [('8UIW', 'N')])
        self.assertGreater(hits[0]['coverage'], 0.8)


class TestFamilyOption(unittest.TestCase):
    """PredictConfig.family: which method runs, what the metadata record, and that nothing here ends a prediction."""

    A = {'pdb': '1AAA', 'chain': 'A', 'class': 'c1', 'release': '2020-01-01', 'source': 'family profile RFX toy',
         'evalue': 1e-9, 'aligned': [(0, 0)], 'coverage': 0.9, 'identity': 0.6}
    B = {'pdb': '2BBB', 'chain': 'B', 'class': 'c2', 'release': '2021-01-01', 'source': 'Rfam RFX toy',
         'evalue': 1e-9, 'aligned': [(0, 0)], 'coverage': 0.8, 'identity': 0.5}

    def run_mode(self, mode, profiles='ok', infernal='ok', **config):
        from unittest import mock
        from rnafold3d import predict as PRED, profiles as PR, family as FAM
        outer = self

        class FakeProfiles:
            version = 'toy profiles'

            def alignments(self, seq, lib, cutoff=None, exclude=()):
                if profiles == 'boom':
                    raise ZeroDivisionError('a bug')
                return [dict(outer.A)], [{'family': 'toy', 'accession': 'RFX', 'bits': 50.0}]

        class FakeBridge:
            def __init__(self, lib):
                if infernal == 'missing':
                    raise FAM.FamilyError('Infernal program cmscan not found')

            def alignments(self, seq, cutoff=None, exclude=()):
                return [dict(outer.B)], [{'family': 'toy', 'accession': 'RFX', 'evalue': 1e-9}]
        said, meta = [], {}
        with mock.patch.object(PR, 'load', lambda path=None: None if profiles == 'absent' else FakeProfiles()), \
                mock.patch.object(FAM, 'Bridge', FakeBridge):
            out = PRED._family_alignments('GGGAAACCC', PredictConfig(family=mode, **config), None, said.append, meta)
        return out, meta, said

    def test_each_value_runs_its_method(self):
        out, meta, _said = self.run_mode('profiles')
        self.assertEqual([x['pdb'] for x in out], ['1AAA'])
        self.assertEqual(meta['family']['methods'], ['profiles'])
        out, meta, _said = self.run_mode('infernal')
        self.assertEqual([x['pdb'] for x in out], ['2BBB'])
        self.assertEqual(meta['family']['methods'], ['infernal'])
        out, meta, said = self.run_mode('auto')
        self.assertEqual([x['pdb'] for x in out], ['1AAA', '2BBB'])            # Infernal's last: it decides for a chain both align
        self.assertEqual(meta['family']['methods'], ['profiles', 'infernal'])
        self.assertEqual([f['method'] for f in meta['family']['families']], ['profiles', 'infernal'])
        self.assertEqual(len(meta['family']['alignments']), 2)
        self.assertNotIn('aligned', meta['family']['alignments'][0])
        self.assertEqual(len(said), 2)

    def test_profile_alignments_carry_their_own_limit(self):
        # a profile aligns less surely than a covariance model: its alignments are used only when the built-in
        # search finds no template (limit 0.0); the alignments of Infernal stay under the general limit
        out, _meta, _said = self.run_mode('auto')
        self.assertEqual(out[0]['below'], 0.0)
        self.assertEqual(out[0]['min_coverage'], 0.6)
        self.assertNotIn('below', out[1])
        self.assertNotIn('min_coverage', out[1])
        out, _meta, _said = self.run_mode('profiles', family_profiles_below=0.7)
        self.assertEqual(out[0]['below'], 0.7)
        self.assertEqual(PredictConfig().family_profiles_below, 0.0)
        self.assertEqual(PredictConfig().template_alignments_below, 0.7)

    def test_auto_without_infernal_uses_the_profiles_and_says_nothing_more(self):
        out, meta, said = self.run_mode('auto', infernal='missing')
        self.assertEqual([x['pdb'] for x in out], ['1AAA'])
        self.assertEqual(meta['family']['methods'], ['profiles'])
        self.assertNotIn('error', meta['family'])
        self.assertEqual(len(said), 1)

    def test_what_is_asked_for_and_missing_is_reported(self):
        out, meta, said = self.run_mode('infernal', infernal='missing')
        self.assertEqual(out, ())
        self.assertIn('cmscan', meta['family']['error'])
        self.assertTrue(any('cmscan' in s for s in said))
        out, meta, _said = self.run_mode('profiles', profiles='absent')
        self.assertEqual(out, ())
        self.assertIn('not installed', meta['family']['error'])

    def test_a_failure_inside_a_method_does_not_end_the_prediction(self):
        out, meta, _said = self.run_mode('auto', profiles='boom')
        self.assertEqual([x['pdb'] for x in out], ['2BBB'])                    # the other method still runs
        self.assertIn('ZeroDivisionError', meta['family']['error'])


if __name__ == '__main__':
    unittest.main()
