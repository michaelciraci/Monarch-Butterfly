import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from headroom import cases, convolution_work, evaluate, predict
from scorecard import collect
from sweep import run_group


class Headroom(unittest.TestCase):
    def setUp(self):
        self.doc = dict(trials=3, variants={v: dict(sizes=[97]) for v in ['default', 'tiled']},
                        references=dict(auto=[
                            dict(implementation=name, size=97, precision=p, direction=d, trial=i,
                                 monarch_ns=cost, rustfft_ns=ref)
                            for p in ('f32', 'f64') for d in ('forward', 'inverse')
                            for name, cost, ref in [('default', 10, 11), ('tiled', 8, 7)]
                            for i in (1, 2, 3)]))

    def test_sse_uses_paired_samples_and_replays_old_files(self):
        refs = self.doc['references']
        self.assertEqual(next(cases(self.doc, 'CPU', 'SSE2'))['references']['default'], 10 / 11)
        refs['sse'] = [dict(row, monarch_ns=3, rustfft_ns=4) for row in refs['auto']]
        self.assertEqual(next(cases(self.doc, 'CPU', 'SSE2'))['references']['default'], 0.75)

    def test_best_time_and_best_reference_are_distinct(self):
        data = list(cases(self.doc, 'CPU', 'AVX'))
        rows = list(evaluate(data))
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertTrue(row['any_win'])
            self.assertEqual(row['best'], 'tiled')
            if row['model'] == 'best observed':
                self.assertGreater(row['over_rustfft'], 1)
                self.assertEqual(row['over_production'], 0.8)
            else:
                self.assertEqual(row['selected'], 'default')
                self.assertEqual(row['over_best'], 1.25)
        self.doc['references']['auto'].pop()
        with self.assertRaisesRegex(ValueError, 'missing'):
            list(cases(self.doc, 'CPU', 'AVX'))

    def test_length_and_cpu_exclusions_and_margin(self):
        case = next(cases(self.doc, 'A', 'AVX'))
        peers = [dict(case, size=n) for n in (97, 101, 103)]
        peers += [dict(case, cpu='B', size=n) for n in (97, 101)]
        self.assertEqual(predict(case, peers, False), 'tiled')
        self.assertEqual(predict(case, peers, True), 'default')
        peers.append(dict(case, cpu='B', size=107))
        self.assertEqual(predict(case, peers, True), 'tiled')
        case['costs']['tiled'] = 0.99
        self.assertEqual(predict(case, peers, True), 'default')

    def test_scaled_prime_estimate_excludes_target_and_respects_padding(self):
        def point(n):
            return dict(size=n, family='odd-butterfly', cpu='A',
                        costs={'default': 1, 'reversed': 7 * convolution_work(n)})
        data = [point(n) for n in (107, 167, 179)]
        self.assertGreater(convolution_work(131), convolution_work(127))
        self.assertEqual(predict(data[0], data, False, scale=True), 'default')
        data[-1]['costs']['reversed'] = 1000
        self.assertEqual(predict(data[-1], data, False, scale=True), 'reversed')

    def test_larger_lengths_do_not_train_on_each_other(self):
        sample = next(cases(self.doc, 'A', 'AVX'))
        training = [dict(sample, size=n) for n in (97, 101)]
        future = [dict(sample, size=n, costs={'default': 1, 'tiled': 2}) for n in (211, 229, 233)]
        results = list(evaluate(future, training))
        held = [r for r in results if r['model'] == 'held-out length']
        self.assertEqual([r['selected'] for r in held], ['tiled'] * 3)
        with self.assertRaisesRegex(ValueError, 'disjoint'):
            list(evaluate(training, training))

    def test_separate_sse_reference(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            calls = []
            def measure(binary, name, trial, reference='auto'):
                calls.append((binary.name, trial, reference))
                return [dict(r, implementation=name, rustfft_ns=20 if reference == 'sse' else 5)
                        for r in self.doc['references']['auto']
                        if r['implementation'] == 'default' and r['trial'] == trial + 1]
            primary, control, extra = [], [], []
            with patch('sweep.build'), patch('sweep.measure', measure):
                run_group(root, {'candidate': (None, []), 'previous_candidate': (None, [])},
                          [97], 3, primary, control, extra)
            self.assertEqual([i for i, c in enumerate(calls) if c[-1] == 'sse'], [2, 3, 8])
            self.assertEqual(len(primary), len(control))
            self.assertTrue(all(r['rustfft_ns'] == 5 for r in primary + control))
            meta = dict(trials=3, platform='Linux', machine='x86_64', revision='test',
                        dirty_checkout=False, reusable_reference='process_immutable_with_scratch',
                        variants={'candidate': dict(sizes=[97], feature='simd-audit-sse2')})
            shard = root / 'x86'
            shard.mkdir()
            doc = dict(metadata=meta, reusable=primary, rustfft_sse=extra)
            with patch('scorecard.CASES', {(r['size'], r['precision'], r['direction']) for r in extra}):
                path = shard / 'results.json'
                path.write_text(json.dumps(doc))
                scores = collect(root, 'test', sse=True)
                self.assertEqual(set(scores['SSE2 vs SSE4.1'].values()), {0.5})
                extra.pop()
                path.write_text(json.dumps(doc))
                with self.assertRaisesRegex(ValueError, 'missing'):
                    collect(root, 'test', sse=True)
