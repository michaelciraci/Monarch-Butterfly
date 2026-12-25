import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from scorecard import collect, reusable_rows
from sweep import run_group


class ReusableScorecard(unittest.TestCase):
    def setUp(self):
        self.document = {
            'metadata': {
                'trials': 3,
                'variants': {'candidate': {'sizes': [8]}, 'avx_fma': {'sizes': [8]}},
                'reusable_reference': 'process_immutable_with_scratch',
            },
            'reusable': [
                dict(implementation=name, size=8, precision=precision, direction=direction,
                     trial=trial, monarch_ns=m, rustfft_ns=r * scale)
                for name, scale in [('candidate', 1), ('avx_fma', 2)]
                for precision in ('f32', 'f64') for direction in ('forward', 'inverse')
                for trial, (m, r) in enumerate([(2, 1), (3, 10), (40, 20)], 1)
            ],
        }

    def test_each_backend_uses_its_own_paired_reference(self):
        rows = reusable_rows(self.document)
        self.assertEqual(len(rows), 4)
        for row in rows:
            # Median of 2, 0.3 and 2. Dividing the two medians would yield 0.3.
            self.assertEqual(row['candidate_over_auto'], 2)
            self.assertEqual(row['fma_over_auto'], 1)

    def test_all_five_backends_stay_distinct(self):
        cases = {(8, p, d) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        with TemporaryDirectory() as directory, patch('scorecard.CASES', cases):
            for system, cpu, start in [('macOS', 'arm64', 4), ('Linux', 'aarch64', 5), ('Linux', 'x86_64', 1)]:
                names = ['candidate']
                if cpu == 'x86_64':
                    names.extend(['avx_backend', 'avx_fma'])
                meta = dict(self.document['metadata'], platform=system, machine=cpu,
                            revision='test', dirty_checkout=False,
                            variants={name: {'sizes': [8]} for name in names})
                samples = [dict(row, implementation=name, monarch_ns=i, rustfft_ns=1)
                           for i, name in enumerate(names, start) for row in self.document['reusable']
                           if row['implementation'] == 'candidate']
                shard = Path(directory) / cpu
                shard.mkdir()
                doc = dict(metadata=meta, reusable=samples)
                if cpu == 'x86_64':
                    meta['variants']['candidate']['flags'] = '-C target-cpu=x86-64'
                    doc['rustfft_sse'] = [dict(r, monarch_ns=7) for r in samples if r['implementation'] == 'candidate']
                (shard / 'results.json').write_text(json.dumps(doc))
            scores = collect(Path(directory), 'test')
            self.assertEqual(len(scores), 5)
            self.assertEqual(set(scores['NEON — Apple Silicon'].values()), {4})
            self.assertEqual(set(scores['NEON — Linux ARM'].values()), {5})
            self.assertEqual(set(scores['SSE2 vs SSE4.1'].values()), {7})
            self.assertEqual(set(collect(Path(directory), 'test', auto=True)['SSE2'].values()), {1})
            self.assertEqual(set(scores['AVX'].values()), {2})
            self.assertEqual(set(scores['AVX+FMA'].values()), {3})

    def test_partial_sweeps_score_only_measured_backends(self):
        cases = {(8, p, d) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        with TemporaryDirectory() as directory, patch('scorecard.CASES', cases):
            path = Path(directory) / 'avx512/results.json'
            path.parent.mkdir()
            meta = dict(self.document['metadata'], platform='Linux', machine='x86_64', revision='test',
                        dirty_checkout=False, variants={'avx_fma': {'sizes': [8]}})
            samples = [r for r in self.document['reusable'] if r['implementation'] == 'avx_fma']
            for system in ('Linux', 'macOS'):
                meta['platform'] = system
                path.write_text(json.dumps(dict(metadata=meta, reusable=samples)))
                for auto in (False, True):
                    self.assertEqual(list(collect(Path(directory), 'test', auto=auto)), ['AVX+FMA'])
            # A backend that was started still needs every case.
            with patch('scorecard.CASES', cases | {(9, 'f32', 'forward')}):
                with self.assertRaisesRegex(ValueError, 'expected all 5'):
                    collect(Path(directory), 'test')

    def test_separate_sse_reference(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            calls = []
            def measure(binary, name, trial, reference='auto'):
                calls.append((binary.name, trial, reference))
                return [dict(r, implementation=name, monarch_ns=10, rustfft_ns=20 if reference == 'sse' else 5)
                        for r in self.document['reusable']
                        if r['implementation'] == 'candidate' and r['trial'] == trial + 1]
            primary, control, extra = [], [], []
            with patch('sweep.build'), patch('sweep.measure', measure):
                run_group(root, {'candidate': (None, ''), 'previous_candidate': (None, '')},
                          [8], 3, primary, control, extra)
            self.assertEqual([i for i, c in enumerate(calls) if c[-1] == 'sse'], [2, 3, 8])
            self.assertEqual(len(primary), len(control))
            self.assertTrue(all(r['rustfft_ns'] == 5 for r in primary + control))
            meta = dict(trials=3, platform='Linux', machine='x86_64', revision='test',
                        dirty_checkout=False, reusable_reference='process_immutable_with_scratch',
                        variants={'candidate': dict(sizes=[8], flags='-C target-cpu=x86-64')})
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

    def test_missing_or_duplicate_trial(self):
        samples = self.document['reusable']
        last = samples.pop()
        with self.assertRaisesRegex(ValueError, 'missing'):
            reusable_rows(self.document)
        samples.extend([last, last])
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            reusable_rows(self.document)

    def test_invalid_timing(self):
        for key in ('monarch_ns', 'rustfft_ns'):
            for bad in (0, -1, float('nan'), float('inf')):
                with self.subTest(key=key, bad=bad):
                    sample = self.document['reusable'][0]
                    old, sample[key] = sample[key], bad
                    with self.assertRaisesRegex(ValueError, 'invalid'):
                        reusable_rows(self.document)
                    sample[key] = old
