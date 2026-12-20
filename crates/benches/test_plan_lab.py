import csv
import io
import json
from contextlib import redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import plan_lab as lab


def document():
    sizes = [9, 24]
    plans = lab.variants(sizes, 'sse2')
    samples = [dict(implementation=name, size=n, precision=p, direction=d, trial=t,
                    monarch_ns=100 if name == 'production' else 80, rustfft_ns=200)
               for name, plan in plans.items() for n in plan['sizes']
               for p in ('f32', 'f64') for d in ('forward', 'inverse') for t in (1, 2)]
    meta = dict(revision='a', source='b', rustc='rustc 1', system='Linux', machine='x86_64',
                cpu='cpu1', microarchitecture='arch', backend='sse2', features=['sse2'])
    return dict(schema=lab.SCHEMA, run='one', sizes=sizes, variants=plans, metadata=meta,
                samples=samples, trials=2)


class PlanLab(unittest.TestCase):
    def test_catalogue(self):
        plans = lab.variants(list(range(1, 201)), 'native')
        self.assertEqual(plans['direct']['sizes'], list(lab.RADICES))
        actual = {(p['height'], n // p['height']) for p in plans.values()
                  if p['height'] > 1 for n in p['sizes']}
        self.assertEqual(actual, {(h, w) for h in lab.RADICES for w in lab.RADICES
                                  if w >= 4 and h * w <= 200})
        self.assertEqual(set(lab.variants([131], 'sse2')), {'production', 'legacy-product', 'grouped'})
        self.assertEqual(set(lab.variants([131], 'avx')), {'production'})

    def test_balanced_order(self):
        names = ['production', 'direct', 'mixed-4']
        for t in range(0, 6, 2):
            self.assertEqual(lab.schedule(names, t), lab.schedule(names, t + 1)[::-1])
        self.assertEqual({lab.schedule(names, t)[0] for t in (0, 2, 4)}, set(names))

    def test_missing_duplicate_invalid_and_mislabeled_samples(self):
        for change in (lambda d: d['samples'].pop(), lambda d: d['samples'].append(d['samples'][0]),
                       lambda d: d['samples'][0].update(monarch_ns=float('nan')),
                       lambda d: d['variants']['mixed-2'].update(height=3)):
            doc = document()
            change(doc)
            with self.assertRaises(ValueError):
                lab.validate(doc)

    def test_paired_ratios_and_controls(self):
        doc = document()
        for r in doc['samples']:
            if r['implementation'] == 'production' and r['trial'] == 2:
                r['monarch_ns'] = 200
        rows = [r for r in lab.results(doc) if r['candidate'] == 'legacy-inverse']
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertEqual((r['size'], r['direction'], r['faster']), (9, 'inverse', 2))
            self.assertAlmostEqual(r['over_production'], 0.6)
            self.assertAlmostEqual(r['over_rustfft'], 0.4)

    def test_coverage_separates_cpus_and_rejects_duplicates(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            doc = document()
            (root / 'lab-a.json').write_text(json.dumps(doc))
            doc['metadata']['cpu'] = 'cpu2'
            doc['run'] = 'two'
            (root / 'lab-b.json').write_text(json.dumps(doc))
            out, err = io.StringIO(), io.StringIO()
            with redirect_stderr(err):
                lab.report(root, [9, 10], out)
            self.assertEqual(err.getvalue().count('1/2 lengths, missing 10'), 2)
            self.assertEqual({r['cpu'] for r in csv.DictReader(io.StringIO(out.getvalue()))}, {'cpu1', 'cpu2'})
            (root / 'lab-c.json').write_text(json.dumps(doc))
            with self.assertRaises(ValueError):
                lab.report(root, [9], io.StringIO())

    def test_unavailable_backend(self):
        with patch.object(lab.platform, 'machine', return_value='x86_64'), \
                patch.object(lab, 'command', return_value='target_feature="sse2"'):
            with self.assertRaises(ValueError):
                lab.metadata('fma')
