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
                                if backend == 'default':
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
            self.assertEqual(run.call_count, 4 * 3 * 2)
            data = audit.collect(root, 'abc')
            targets = [r for r in data if r['prime']]
            self.assertEqual(len(targets), 4 * 3 * 14 * 4)
            self.assertEqual(len(data) - len(targets), 4 * 3 * 6 * 4)
            for row in data:
                self.assertAlmostEqual(row['ratio'], 0.475)
                self.assertEqual(row['faster'], audit.TRIALS)
                self.assertGreater(row['old_ref'], 1)
                self.assertLess(row['new_ref'], 1)
            with redirect_stdout(io.StringIO()) as report:
                audit.summarize(data)
            self.assertIn('|sse2-0|f32|all|28|0|28|28|0|-52.50%|', report.getvalue())
            self.assertIn('|avx-3|f64|controls|12|', report.getvalue())
            self.assertIn('|fma|f32|28|28|28|0|0|', report.getvalue())
            self.assertIn('|fma-2|f64|prime < 53|8|', report.getvalue())
            with self.assertRaisesRegex(ValueError, 'revision'):
                audit.collect(root, 'other')
            path = root / '0/paired.json'
            doc = json.loads(path.read_text())
            batch = doc['results']['sse2']
            batch['features']['good_thomas'].append('simd-audit-avx')
            with self.assertRaisesRegex(ValueError, 'features'):
                list(audit.cases(doc))
            batch['features']['good_thomas'].pop()
            batch['samples'].pop()
            with self.assertRaisesRegex(ValueError, 'missing'):
                list(audit.cases(doc))
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                audit.collect(root, 'abc')

    def test_repeated_workloads_and_independent_features(self):
        self.assertEqual(audit.TARGETS, [74, 82, 86, 94, 106, 118, 122, 134,
                                         142, 146, 158, 166, 178, 194])
        self.assertFalse(set(audit.TARGETS).intersection(audit.CONTROLS))
        for backend, sizes, flags in audit.batches():
            self.assertEqual(sizes, sorted(audit.TARGETS + list(audit.CONTROLS)))
            self.assertEqual(flags['default'], ['simd-audit-' + backend])
            self.assertEqual(flags['good_thomas'], flags['default'] + ['planner-audit-twice-prime'])

    def test_runner_disagreement_is_counted_once(self):
        rows = [dict(comparison=f'avx-{i}', backend='avx', precision='f32', size=74, prime=37,
                     shard=i, cpu='same model', direction='forward', ratio=ratio, best=ratio,
                     faster=6 if ratio < 1 else 0, drift=1, old_ref=0.95, new_ref=0.95 * ratio)
                for i, ratio in enumerate([0.8, 0.9, 1.1, 1.2])]
        with redirect_stdout(io.StringIO()) as report:
            audit.summarize(rows)
        self.assertIn('|1|0|0|1|1|', report.getvalue())
