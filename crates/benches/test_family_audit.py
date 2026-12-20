import csv
import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import family_audit as audit


class FamilyAudit(unittest.TestCase):
    def test_backend_and_sample_scope(self):
        counts = {'fused': 14, 'padded': 4, 'product': 16,
                  'radix25': 2, 'smooth': 14, 'eleven': 15, 'small': 2, 'prime': 9}
        for study, count in counts.items():
            self.assertEqual(len(audit.TARGETS[study]), count)
            for backend in ('native', 'sse2', 'avx', 'fma'):
                if study in ('smooth', 'eleven', 'fused') and backend != 'sse2':
                    with self.assertRaises(ValueError):
                        audit.configuration(study, backend)
                    continue
                variants = audit.configuration(study, backend)
                flags = [] if backend == 'native' else ['simd-audit-' + backend]
                legacy = study in ('small', 'radix25')
                self.assertEqual(variants['default']['features'],
                                 flags + (['planner-audit-legacy-' + study] if legacy else []))
                self.assertEqual(variants['candidate']['features'],
                                 flags + ([] if legacy else ['planner-audit-' + study]))
                self.assertEqual(variants['candidate']['sizes'], variants['default']['sizes'])
                self.assertLessEqual(len(variants['default']['sizes']), 20)
        radix = audit.configuration('radix25', 'native')['default']['sizes']
        self.assertTrue(set(range(25, 201, 25)).issubset(radix))

    def test_experiment_targets_and_controls(self):
        self.assertEqual(audit.TARGETS['fused'], audit.TARGETS['smooth'])
        self.assertEqual(audit.TARGETS['padded'], [83, 107, 167, 179])
        for n in audit.TARGETS['product']:
            for precision in ('f32', 'f64'):
                self.assertEqual(audit.planner(n, precision, True), 'interleaved-rader')
                self.assertEqual(audit.planner(n - 1, precision, True), 'interleaved-mixed')
        self.assertTrue({102, 112, 162}.issubset(audit.CONTROLS['product']))

    def test_small_report_scope(self):
        for machine in ('aarch64', 'x86_64'):
            backend = 'native' if machine == 'aarch64' else 'sse2'
            variants = audit.configuration('small', backend)
            samples = [dict(size=n, precision=p, direction=direction, trial=trial,
                            implementation=name, monarch_ns=1, rustfft_ns=2)
                       for name in variants for n in variants[name]['sizes']
                       for p in ('f32', 'f64') for direction in ('forward', 'inverse')
                       for trial in range(1, audit.TRIALS + 1)]
            rows = audit.cases(dict(study='small', machine=machine, backend=backend,
                                    variants=variants, samples=samples, trials=audit.TRIALS))
            targets = {(r['size'], r['precision']) for r in rows if r['group'] == 'target'}
            expected = {(6, 'f32'), (6, 'f64')}
            if machine == 'x86_64':
                expected.add((5, 'f32'))
            self.assertEqual(targets, expected)

    def test_paired_report_and_validation(self):
        events = []

        def measure(binary, name, trial):
            events.append(name)
            for n in audit.configuration('prime', 'avx')['default']['sizes']:
                for p in ('f32', 'f64'):
                    for direction in ('forward', 'inverse'):
                        base = [100, 1000, 200][trial % 3]
                        current = [105, 100, 240][trial % 3]
                        yield dict(size=n, precision=p, direction=direction, trial=trial + 1,
                                   implementation=name, monarch_ns=base if name == 'default' else current,
                                   rustfft_ns=100 if name == 'default' else 110)

        with patch.object(audit.platform, 'machine', return_value='x86_64'), \
                patch.object(audit.subprocess, 'run') as accuracy, \
                patch('sweep.build', side_effect=lambda *args: events.append('build')), \
                patch('sweep.measure', side_effect=measure):
            doc = audit.measure('prime', 'avx')
        self.assertIn('simd-audit-avx,planner-audit-prime', accuracy.call_args.args[0])
        self.assertEqual(events, ['build', 'build'] + ['default', 'candidate', 'candidate', 'default'] * 3)
        doc['samples'].reverse()
        rows = list(audit.cases(doc))
        self.assertEqual(sum(r['group'] == 'target' for r in rows), 32)
        for r in rows:
            if r['size'] in (149, 173):
                self.assertEqual(r['group'], 'target' if r['precision'] == 'f32' else 'control')
            self.assertEqual((r['ratio'], r['drift'], r['faster'], r['over_5']), (1.05, 1.1, 2, 2))
        with TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()) as out:
            path = Path(tmp) / 'cases.csv'
            audit.report(doc, path)
            with path.open() as file:
                self.assertEqual(len(list(csv.DictReader(file))), len(rows))
            self.assertIn('target | f64 | 14', out.getvalue())
        doc['samples'].pop()
        with self.assertRaisesRegex(ValueError, 'missing'):
            list(audit.cases(doc))
        doc['variants']['candidate']['features'].append('simd-audit-sse2')
        with self.assertRaisesRegex(ValueError, 'configuration'):
            list(audit.cases(doc))
