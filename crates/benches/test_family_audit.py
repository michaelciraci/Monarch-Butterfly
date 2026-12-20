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
        counts = {'radix25': 2, 'smooth': 14, 'eleven': 15, 'small': 5, 'prime': 9}
        for study, count in counts.items():
            self.assertEqual(len(audit.TARGETS[study]), count)
            for backend in ('native', 'sse2', 'avx', 'fma'):
                if study in ('smooth', 'eleven') and backend != 'sse2':
                    with self.assertRaises(ValueError):
                        audit.configuration(study, backend)
                    continue
                variants = audit.configuration(study, backend)
                flags = [] if backend == 'native' else ['simd-audit-' + backend]
                self.assertEqual(variants['default']['features'], flags)
                self.assertEqual(variants['candidate']['features'], flags + ['planner-audit-' + study])
                self.assertEqual(variants['candidate']['sizes'], variants['default']['sizes'])
                self.assertLessEqual(len(variants['default']['sizes']), 20)
        radix = audit.configuration('radix25', 'native')['default']['sizes']
        self.assertTrue(set(range(25, 201, 25)).issubset(radix))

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
