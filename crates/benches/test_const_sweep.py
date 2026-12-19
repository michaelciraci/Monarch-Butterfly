import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import const_sweep as audit


class ScheduleSweep(unittest.TestCase):
    def test_complete_grid_and_pairing(self):
        def run_group(work, builds, sizes, trials, current, control):
            self.assertLessEqual(len(sizes), 20)
            for backend in audit.BACKENDS:
                for n in sizes:
                    for p in ('f32', 'f64'):
                        for d in ('forward', 'inverse'):
                            for trial in range(trials):
                                case = dict(implementation=backend, size=n, precision=p,
                                            direction=d, trial=trial + 1, rustfft_ns=100)
                                control.append(dict(case, monarch_ns=200 if trial % 2 else 110))
                                current.append(dict(case, monarch_ns=90 if trial % 2 else 55))
            current.reverse()

        with TemporaryDirectory() as tmp, patch('const_sweep.platform.machine', return_value='x86_64'), \
                patch('const_sweep.command', return_value='abc'), patch('const_sweep.subprocess.run') as run, \
                patch('const_sweep.run_group', run_group):
            root = Path(tmp)
            for i in range(audit.SHARDS):
                audit.measure_shard(i, root / str(i))
            self.assertEqual(run.call_count, audit.SHARDS * 3)
            data = audit.collect(root, 'abc')
            targets = [r for r in data if r['height']]
            self.assertEqual(len(targets), 117 * 3 * 4)
            self.assertEqual(len({r['size'] for r in targets}), 117)
            self.assertEqual(len(data) - len(targets), 3 * 3 * 4 * audit.SHARDS)
            for row in targets:
                self.assertAlmostEqual(row['ratio'], 0.475)
                self.assertEqual(row['faster'], audit.TRIALS)
                self.assertGreater(row['old_ref'], 1)
                self.assertLess(row['new_ref'], 1)
            with redirect_stdout(io.StringIO()) as report:
                audit.summarize(data)
            self.assertIn('|avx|f64|all|234|0|234|234|0|-52.50%|', report.getvalue())
            self.assertIn('|overall|both|all|1404|0|1404|1404|0|', report.getvalue())
            self.assertIn('|sse2|f32|new|216|', report.getvalue())
            with self.assertRaisesRegex(ValueError, 'revision'):
                audit.collect(root, 'other')
            path = root / '0/paired.json'
            doc = json.loads(path.read_text())
            doc['candidate'].pop()
            with self.assertRaisesRegex(ValueError, 'missing'):
                list(audit.cases(doc))
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                audit.collect(root, 'abc')

    def test_pilot_and_controls(self):
        self.assertEqual(audit.shape(135), (9, 15))
        self.assertEqual(audit.shape(162), (9, 18))
        self.assertFalse(set(audit.CONTROLS).intersection(audit.TARGETS))
