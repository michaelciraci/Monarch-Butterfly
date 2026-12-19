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
            self.assertEqual(run.call_count, 4 * 7 * 2 + 2 * 6 * 2)
            data = audit.collect(root, 'abc')
            sse = [r for r in data if r['comparison'].startswith('four')]
            targets = [r for r in sse if r['height']]
            self.assertEqual(len(targets), 117 * 4 * 4)
            self.assertEqual(len({r['size'] for r in targets}), 117)
            self.assertEqual(len(sse) - len(targets), 3 * 4 * 4 * 7)
            self.assertEqual(len(data) - len(sse), 2 * 3 * (28 + 6) * 4)
            for row in data:
                self.assertAlmostEqual(row['ratio'], 0.475)
                self.assertEqual(row['faster'], audit.TRIALS)
                self.assertGreater(row['old_ref'], 1)
                self.assertLess(row['new_ref'], 1)
            with redirect_stdout(io.StringIO()) as report:
                audit.summarize(data)
            self.assertIn('|four-0|f32|all|234|0|234|234|0|-52.50%|', report.getvalue())
            self.assertIn('|four-3|f64|unchanged f64|234|', report.getvalue())
            self.assertIn('|234|234|234|0|0|', report.getvalue())
            self.assertIn('|composite-avx-4|f64|all|56|0|56|56|0|', report.getvalue())
            self.assertIn('|composite-fma-5|f32|large prime|52|', report.getvalue())
            with self.assertRaisesRegex(ValueError, 'revision'):
                audit.collect(root, 'other')
            path = root / '0/paired.json'
            doc = json.loads(path.read_text())
            batch = doc['results']['four-0']
            batch['features']['four'].append('planner-audit-composite')
            with self.assertRaisesRegex(ValueError, 'features'):
                list(audit.cases(doc))
            batch['features']['four'].pop()
            batch['samples'].pop()
            with self.assertRaisesRegex(ValueError, 'missing'):
                list(audit.cases(doc))
            path.unlink()
            with self.assertRaisesRegex(ValueError, 'incomplete'):
                audit.collect(root, 'abc')

    def test_repeated_workloads_and_independent_features(self):
        for shard in range(4):
            self.assertEqual(list(audit.batches(shard)), list(audit.batches(0)))
            sizes = []
            for _, batch, flags in audit.batches(shard):
                self.assertEqual(flags, dict(default=['simd-audit-sse2'], four=['planner-audit-four']))
                sizes.extend(n for n in batch if n not in audit.CONTROLS)
            self.assertEqual(sorted(sizes), audit.TARGETS)
        self.assertEqual(list(audit.batches(4)), list(audit.batches(5)))
        for backend in ('sse2', 'avx', 'fma'):
            sizes = []
            for label, batch, flags in audit.batches(4):
                if label.startswith(backend):
                    self.assertEqual(flags['default'], ['simd-audit-' + backend])
                    self.assertEqual(flags['composite'], flags['default'] + ['planner-audit-composite'])
                    sizes.extend(n for n in batch if n not in audit.CONTROLS)
            self.assertEqual(sorted(sizes), audit.COMPOSITES)
            self.assertEqual(len(sizes), 28)

    def test_runner_disagreement_is_counted_once(self):
        rows = [dict(comparison=f'four-{i}', precision='f32', size=48, height=6, width=8,
                     shard=i, cpu='same model', direction='forward', ratio=ratio, best=ratio,
                     faster=6 if ratio < 1 else 0, drift=1, old_ref=0.95, new_ref=0.95 * ratio)
                for i, ratio in enumerate([0.8, 0.9, 1.1, 1.2])]
        with redirect_stdout(io.StringIO()) as report:
            audit.summarize(rows)
        self.assertIn('|1|0|0|1|1|', report.getvalue())

    def test_shapes_and_controls(self):
        self.assertEqual(audit.shape(148), (4, 37))
        self.assertEqual(audit.shape(175), (7, 25))
        self.assertEqual(audit.shape(135), (9, 15))
        self.assertEqual(audit.shape(162), (9, 18))
        self.assertFalse(set(audit.CONTROLS).intersection(audit.TARGETS))
