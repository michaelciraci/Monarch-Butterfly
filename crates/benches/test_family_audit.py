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
        counts = {'inverse': 6, 'radix3': 14, 'blocked': 9, 'grouped': 2}
        self.assertEqual(set(audit.TARGETS), set(counts))
        for study, count in counts.items():
            self.assertEqual(len(audit.TARGETS[study]), count)
            for backend in ('native', 'sse2', 'avx', 'fma'):
                if study == 'grouped' and backend != 'sse2':
                    with self.assertRaises(ValueError):
                        audit.configuration(study, backend)
                    continue
                variants = audit.configuration(study, backend)
                flags = [] if backend == 'native' else ['simd-audit-' + backend]
                before, after = ('legacy-inverse', None) if study == 'inverse' else (None, study)
                for name, feature in [('default', before), ('candidate', after)]:
                    self.assertEqual(variants[name]['features'],
                                     flags + (['planner-audit-' + feature] if feature else []))
                self.assertEqual(variants['candidate']['sizes'], variants['default']['sizes'])
                self.assertLessEqual(len(variants['default']['sizes']), 20)

    def test_direction_and_precision_scope(self):
        for study, machine, system, count in [
                ('inverse', 'x86_64', 'Linux', 6), ('inverse', 'arm64', 'Darwin', 5),
                ('grouped', 'x86_64', 'Linux', 4)]:
            backend = 'sse2' if machine == 'x86_64' else 'native'
            variants = audit.configuration(study, backend)
            samples = [dict(size=n, precision=p, direction=direction, trial=trial,
                            implementation=name, monarch_ns=1, rustfft_ns=2)
                       for name in variants for n in variants[name]['sizes']
                       for p in ('f32', 'f64') for direction in ('forward', 'inverse')
                       for trial in range(1, audit.TRIALS + 1)]
            rows = audit.cases(dict(study=study, machine=machine, system=system, backend=backend,
                                    variants=variants, samples=samples, trials=audit.TRIALS))
            targets = [r for r in rows if r['group'] == 'target']
            self.assertEqual(len(targets), count)
            if study == 'inverse':
                self.assertTrue(all(r['direction'] == 'inverse' for r in targets))
            else:
                self.assertTrue(all(r['precision'] == 'f64' for r in targets))

    def test_mixed_controls(self):
        for backend in ('sse2', 'avx', 'fma'):
            builds = audit.configuration('inverse', backend)
            for n in (88, 110):
                self.assertIn(n, builds['candidate']['sizes'])
                self.assertFalse(audit.is_target(dict(study='inverse'), n, 'f64', 'inverse'))

    def test_inverse_excludes_direct_rows_and_forward_controls(self):
        doc = dict(study='inverse', machine='x86_64')
        self.assertFalse(audit.is_target(doc, 5, 'f32', 'inverse'))
        self.assertFalse(audit.is_target(doc, 5, 'f64', 'inverse'))
        self.assertFalse(audit.is_target(doc, 9, 'f64', 'forward'))
        self.assertTrue(audit.is_target(doc, 9, 'f64', 'inverse'))
        self.assertFalse(audit.is_target(doc, 6, 'f64', 'inverse'))

    def test_sse_reference(self):
        with patch.object(audit.platform, 'machine', return_value='x86_64'), \
                patch.object(audit.subprocess, 'run'), patch('sweep.build'), \
                patch('sweep.measure', return_value=[]) as measure:
            doc = audit.measure('blocked', 'sse2')
        self.assertEqual(doc['reference'], 'sse')
        self.assertEqual({c.args[-1] for c in measure.call_args_list}, {'sse'})

    def test_paired_report_and_validation(self):
        events = []

        def measure(binary, name, trial, reference):
            self.assertEqual(reference, 'auto')
            events.append(name)
            for n in audit.configuration('blocked', 'avx')['default']['sizes']:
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
            doc = audit.measure('blocked', 'avx')
        self.assertIn('simd-audit-avx,planner-audit-blocked', accuracy.call_args.args[0])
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
