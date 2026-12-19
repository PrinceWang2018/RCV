"""End-to-end switching workflows, including projects made without an HTTP listener."""
import copy
import io
import json
import shutil
import tempfile
import unittest
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from rcv import comparison, data, jobs, rcvfile, server, switch

DEMO = Path(__file__).resolve().parents[1] / 'examples/viewer_demo/HIV1_TAR_prediction'


class TestComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = data.load_document([DEMO])

    def test_global_and_local_fits(self):
        rng = np.random.default_rng(4)
        x = rng.normal(size=(9, 3))
        y = x @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) + 12
        def fit():
            return comparison._geometry(x, y, list(range(9)), [1, 2, 3, 4], [], 9, True)
        self.assertEqual(fit()['global_rmsd_A'], 0)
        self.assertEqual(comparison._tm(y, x, 9), 1)
        y[:4] += 5
        self.assertGreater(fit()['global_rmsd_A'], 1)
        self.assertGreater(fit()['centroid_shift_A'], 1)
        self.assertEqual(fit()['local_rmsd_A'], 0)
        self.assertLess(comparison._tm(y, x, 9), 1)

    def test_missing_atoms_and_bad_indices(self):
        doc = copy.deepcopy(self.doc)
        doc['atoms']['names'] = ['?' if a in ("C4'", "C3'") else a for a in doc['atoms']['names']]
        q = comparison.report(doc)['models'][0]['structure_quality']
        self.assertIsNone(q['global_rmsd_A'])
        self.assertIsNone(q['tm_score_estimate'])
        for args in [dict(reference=-1), dict(region=[0]), dict(region=[1000]), dict(other={'sequence': 'A'})]:
            with self.assertRaises(ValueError):
                comparison.report(self.doc, **args)

    def test_stem_changes_and_edited_positions(self):
        doc = copy.deepcopy(self.doc)
        doc['sequence'] = 'A' + doc['sequence'][1:]
        model = doc['conformations'][0]
        model['pairs'] = [p for p in model['pairs'] if p[:2] != [5, 23]]
        result = comparison.report(self.doc, other=doc)
        q = result['models'][0]['structure_quality']
        self.assertEqual(len(q['stems']), len(result['reference']['stems']))
        self.assertEqual(q['stems_lost'][0][-1], (6, 24))
        self.assertEqual(q['stems_gained'][0][-1], (5, 25))
        self.assertEqual(q['edited_sites'][0]['pos'], 1)
        self.assertEqual(q['edited_sites'][0]['local_rmsd_5nt_A'], 0)
        self.assertEqual(q['largest_moves'], [])
        self.assertEqual(q['reference_stems'][0]['centroid_shift_A'], 0)
        self.assertEqual(len(q['hairpin_loops_gained']), 0)

    def test_project(self):
        n = len(self.doc['sequence'])
        parts = {'probing': {'values': list(range(n)), 'kind': 'SHAPE'},
                 'expdata': {'fit': {'datasets': [{'kind': 'fret', 'agreement': [1.7]*len(self.doc['conformations'])}]}}}
        session = {'view': {'conf': 1, 'selection': [1, 2, 3], 'parts': parts, 'editLog': [{'action': 'undo'}]}}
        payload = rcvfile.pack(self.doc, session=session, app_version='0.7.9')
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            report = json.loads(archive.read('quality.json'))
        self.assertEqual(report['region'], [2, 3, 4])
        self.assertEqual(report['reference']['model'], 2)
        model = report['models'][1]
        q = model['structure_quality']
        self.assertEqual(q['pair_f1'], 1)
        self.assertEqual(q['local_rmsd_A'], 0)
        self.assertTrue(q['h_bond_candidates'])
        self.assertTrue(0 <= model['prediction_confidence']['global'] <= 100)
        self.assertEqual(model['experimental_consistency']['fret_chi2'], 1.7)
        self.assertIn('SHAPE_AUC', model['experimental_consistency'])
        self.assertEqual(rcvfile.unpack(payload)[1], session)

    def test_api(self):
        handler = server.Handler.__new__(server.Handler)
        state = server.AppState('.', [], [])
        handler.server = SimpleNamespace(state=state)
        state.entries['demo'] = SimpleNamespace(doc=self.doc)
        other = copy.deepcopy(self.doc)
        other['sequence'] = 'C' + other['sequence'][1:]
        other['conformations'][0]['pairs'] = []
        handler._body = lambda: {'document': 'demo', 'other_doc': other, 'region': [1, 2]}
        handler._json = lambda value: json.loads(json.dumps(value, allow_nan=False))
        result = handler._api('POST', 'comparison', {})
        self.assertEqual(result['variants'][0], {'pos': 1, 'from': 'G', 'to': 'C'})
        q = result['models'][0]['structure_quality']
        self.assertEqual(q['lost'], result['reference']['pairs'])
        self.assertIsNone(q['local_rmsd_A'])
        self.assertEqual(len(result['positions']), len(q['trace']))
        self.assertEqual(len(result['models']), len(self.doc['conformations']))
        self.assertEqual(q['pair_f1'], 0)
        job = jobs.Job(state, 'test')
        state.jobs[job.id] = job
        job.note('testing log')
        job.run = lambda: (_ for _ in ()).throw(RuntimeError('out of memory'))
        job._main()
        self.assertIn('core', handler._api('GET', 'jobs', {})[0]['diagnosis'])
        self.assertEqual(handler._api('GET', f'jobs/{job.id}/log', {})['notes'][0]['text'], 'testing log')

    @unittest.skipUnless(server.vienna_version(), 'ViennaRNA required')
    def test_landscape(self):
        result = switch.analyse('GGGAAACCC', [{'dbn': '.........'}, {'dbn': '(((...)))'}])
        self.assertEqual(sorted(s['pair_distance'] for s in result['states']), [0, 3])
        self.assertEqual(min(s['delta_energy'] for s in result['states']), 0)
        self.assertAlmostEqual(sum(s['relative'] for s in result['states']), 1)
        self.assertIn('ensemble_kcal_mol', comparison.report(self.doc)['baseline_2d'])


class TestTasks(unittest.TestCase):
    def test_batch_preserves_an_open_ensemble_with_identical_coordinates(self):
        def replay(job, args):
            shutil.copytree(DEMO, job.out)

        with tempfile.TemporaryDirectory() as tmp, patch('rcv.library.record'), patch.object(jobs.PredictJob, 'run_engine', replay):
            state = server.AppState(tmp, [], [])
            key = state.open_paths([DEMO])['id']
            original = state.entries[key]
            batch = jobs.BatchJob(state, {'records': [{'name': 'repeat', 'sequence': original.doc['sequence']}]})
            batch.run()
            saved = rcvfile.read(batch.items[0]['rcv'])[0]
            self.assertEqual(saved['id'], key)
            self.assertEqual(saved['run']['raw_sequence'], original.doc['sequence'])
            self.assertIs(state.entries[key], original)
            self.assertNotIn('run', original.doc)

    def test_batch_reports_a_failed_project_write(self):
        with tempfile.TemporaryDirectory() as tmp, patch('rcv.library.record'):
            state = server.AppState(tmp, [], [])
            batch = jobs.BatchJob(state, {'fasta': '>repeat\nGGCAGAUCUGAGCCUGGGAGCUCUCUGCC'})
            with patch.object(jobs.PredictJob, 'run_engine', lambda job, args: shutil.copytree(DEMO, job.out)), \
                    patch.object(rcvfile, 'write', side_effect=OSError('disk full')):
                batch._main()
            self.assertEqual(batch.status, 'failed')
            self.assertEqual(batch.items[0]['status'], 'failed')
            self.assertIn('disk full', batch.items[0]['error'])
            self.assertIn('Free space', batch.diagnosis())
            self.assertFalse(state.entries)

    def test_live_batch_log(self):
        state = server.AppState('.', [], [])
        job = jobs.VariantJob(state, {'sequence': 'GGGAAACCC', 'sites': 'A4U'})
        job.lines = ['WT · saved']
        job.current = jobs.PredictJob(state, job.records[1])
        job.current.lines.append('sampling')
        self.assertEqual(job.log()['lines'], ['WT · saved', 'Variant · sampling'])
        self.assertEqual(job.lines, ['WT · saved'])

    def test_variant(self):
        state = server.AppState('.', [], [])
        params = {'sequence': 'GGGAAACCC'}
        job = jobs.VariantJob(state, dict(params, sites='G2C+A6U'))
        self.assertEqual(job.records[1]['sequence'], 'GCGAAUCCC')
        job = jobs.VariantJob(state, dict(params, variant='GGG[m6A]AACCC'))
        self.assertEqual(job.records[1]['length'], 9)
        for change in [dict(variant='AAA'), params, dict(sites='G10A'), dict(sites='C2U'), dict(sites='G2C+G2A')]:
            with self.assertRaises(ValueError):
                jobs.VariantJob(state, dict(params, **change))

    def test_masked_dms_values_round_trip(self):
        from rnafold3d.ss import parse_reactivities
        state = server.AppState('.', [], [])
        values = '1e-7\n' * 8 + 'inf\n'
        job = jobs.PredictJob(state, dict(sequence='GGGAAACCC', probing_kind='DMS', probing_text=values))
        self.assertEqual(job.profile, [None]*3 + [1e-7]*5 + [None])
        self.assertEqual(parse_reactivities(job.probing_text, 9), job.profile)

    def test_explicit_structure_overrides_unused_inputs(self):
        state = server.AppState('.', [], [])
        params = dict(sequence='GGGAAACCC', structure='(((...)))', probing_text='0.1', alignment_text='bad')
        job = jobs.PredictJob(state, params)
        self.assertEqual(job.structure, params['structure'])
        self.assertFalse(hasattr(job, 'profile'))

    def test_input_profile_and_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            state = server.AppState(tmp, [], [])
            params = dict(sequence='GGGAAACCC', probing_text='0.4\n'*9, probing_kind='DMS')
            with patch('rcv.jobs.time.strftime', return_value='same'):
                a, b = jobs.PredictJob(state, params), jobs.PredictJob(state, params)
            self.assertNotEqual(a.out, b.out)
            self.assertEqual(a.profile, [None]*3 + [.4]*6)
            self.assertEqual(a.probing_text.splitlines()[:3], ['-999']*3)
