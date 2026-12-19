import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import schedule_sweep as audit


class ScheduleSweep(unittest.TestCase):
    def test_complete_grid_and_pairing(self):
        def run_group(work, builds, sizes, trials, current, control):
            self.assertLessEqual(len(sizes), 20)
            self.assertFalse(control)
            for backend in builds:
                for n in sizes:
                    for p in ('f32', 'f64'):
                        for d in ('forward', 'inverse'):
                            for trial in range(trials):
                                case = dict(implementation=backend, size=n, precision=p,
                                            direction=d, trial=trial + 1, rustfft_ns=100)
                                if backend in ('default', 'legacy'):
                                    time = 200 if trial % 2 else 110
                                else:
                                    time = 90 if trial % 2 else 55
                                current.append(dict(case, monarch_ns=time))
            current.reverse()

        with TemporaryDirectory() as tmp, patch('schedule_sweep.platform.machine', return_value='x86_64'), \
                patch('schedule_sweep.command', return_value='abc'), patch('schedule_sweep.subprocess.run') as run, \
                patch('schedule_sweep.run_group', run_group):
            root = Path(tmp)
            for i in range(audit.SHARDS):
                audit.measure_shard(i, root / str(i))
            self.assertEqual(run.call_count, 7 * 5 + 3 * 4)
            data = audit.collect(root, 'abc')
            sse = [r for r in data if r['comparison'].startswith('sse2')]
            targets = [r for r in sse if r['height']]
            self.assertEqual(len(targets), 117 * 4 * 4)
            self.assertEqual(len({r['size'] for r in targets}), 117)
            self.assertEqual(len(sse) - len(targets), 3 * 4 * 4 * 7)
            self.assertEqual(len(data) - len(sse), 3 * 22 * 4)
            for row in data:
                self.assertAlmostEqual(row['ratio'], 0.475)
                self.assertEqual(row['faster'], audit.TRIALS)
                self.assertGreater(row['old_ref'], 1)
                self.assertLess(row['new_ref'], 1)
            with redirect_stdout(io.StringIO()) as report:
                audit.summarize(data)
            self.assertIn('|sse2-two|f64|all|234|0|234|234|0|-52.50%|', report.getvalue())
            self.assertIn('|sse2-reverse|both|all|468|0|468|468|0|', report.getvalue())
            self.assertIn('|avx-7-full|187|f64|inverse|-52.50%|', report.getvalue())
            self.assertIn('|avx-9-pair|186|f32|forward|-52.50%|', report.getvalue())
            with self.assertRaisesRegex(ValueError, 'revision'):
                audit.collect(root, 'other')
            path = root / '0/paired.json'
            doc = json.loads(path.read_text())
            doc['results']['sse2']['samples'].pop()
            with self.assertRaisesRegex(ValueError, 'missing'):
                list(audit.cases(doc))
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                audit.collect(root, 'abc')

    def test_avx_batch_and_features(self):
        batches = list(audit.batches(7))
        self.assertEqual(batches[0][1], list(range(171, 191)))
        self.assertEqual(batches[1][1], [186, 187])
        self.assertEqual(batches[0][2], dict(legacy=['planner-audit-legacy'],
                                             production=['simd-audit-avx']))

    def test_shapes_and_controls(self):
        self.assertEqual(audit.shape(135), (9, 15))
        self.assertEqual(audit.shape(162), (9, 18))
        self.assertFalse(set(audit.CONTROLS).intersection(audit.TARGETS))
