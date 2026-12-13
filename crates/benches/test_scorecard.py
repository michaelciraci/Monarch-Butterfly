import unittest

from scorecard import reusable_rows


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
