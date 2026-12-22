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
    return dict(schema=1, run='one', sizes=sizes, variants=plans, metadata=meta,
                samples=samples, trials=2)


class PlanLab(unittest.TestCase):
    def test_catalogue(self):
        plans = lab.variants(list(range(1, 201)), 'native')
        self.assertEqual(plans['direct']['sizes'], list(lab.RADICES))
        actual = {(p['height'], n // p['height']) for p in plans.values()
                  if p['height'] > 1 for n in p['sizes']}
        self.assertEqual(actual, {(h, w) for h in lab.RADICES for w in lab.RADICES
                                  if w >= 4 and h * w <= 200})
        self.assertEqual(set(lab.variants([131], 'sse2')), {'production', 'grouped'})
        self.assertEqual(set(lab.variants([131], 'avx')), {'production'})

    def test_focused_variants_match_audit_builds(self):
        for backend in lab.BACKENDS:
            plans = lab.variants(list(range(1, 201)), backend)
            for study, targets in lab.family_audit.TARGETS.items():
                if study in lab.family_audit.SSE_ONLY and backend != 'sse2':
                    continue
                builds = lab.family_audit.configuration(study, backend)
                flags = set(builds['default']['features']) ^ set(builds['candidate']['features'])
                plan, = (p for p in plans.values() if p.get('study') == study)
                self.assertEqual({plan['flag']}, flags)
                self.assertEqual(plan['sizes'], targets)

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


def comparison():
    doc = document()
    doc['schema'] = lab.SCHEMA
    samples = doc.pop('samples')
    doc['targets'] = {}
    for key in ('native', 'x86-64'):
        assembly = {name: {symbol: dict.fromkeys(lab.plan_asm.METRICS, 1)
                           for symbol in lab.plan_asm.symbols(plan['sizes'])}
                    for name, plan in doc['variants'].items()}
        scale = 1 if key == 'native' else 2
        doc['targets'][key] = dict(rustflags=lab.TARGETS[key], features=['sse2'],
                                   samples=[dict(r, monarch_ns=r['monarch_ns'] * scale) for r in samples],
                                   assembly=assembly)
    return doc


class CompilerTargets(unittest.TestCase):
    def test_profiles(self):
        flags = {'native': ['sse2', 'avx', 'fma', 'avx512f'], 'x86-64': ['sse2'],
                 'native-no-avx512': ['sse2', 'avx', 'fma'], 'x86-64-v3': ['sse2', 'avx', 'fma']}
        meta = dict(machine='x86_64', features=flags['native'], backend='sse2')
        with patch.object(lab, 'target_features', side_effect={lab.TARGETS[k]: v for k, v in flags.items()}.__getitem__):
            self.assertEqual(set(lab.profiles(meta, ['compare'])), set(flags))
            meta['backend'] = 'fma'
            self.assertEqual(set(lab.profiles(meta, ['compare'])), set(flags) - {'x86-64'})
            with self.assertRaises(ValueError):
                lab.profiles(meta, ['native', 'x86-64'])
            with self.assertRaises(ValueError):
                lab.profiles(meta, ['x86-64-v3'])
            with self.assertRaises(ValueError):
                lab.check_target(meta, 'native-no-avx512', flags['native'])
            with self.assertRaises(ValueError):
                lab.check_target(meta, 'x86-64-v3', ['avx', 'fma', 'missing'])

    def test_arm_compare_keeps_native_only(self):
        meta = dict(machine='arm64', features=['neon'], backend='native')
        with patch.object(lab, 'target_features', return_value=['neon']):
            self.assertEqual(list(lab.profiles(meta, ['compare'])), ['native'])
            with self.assertRaises(ValueError):
                lab.profiles(meta, ['native', 'x86-64'])

    def test_target_and_algorithm_ratios_are_independent(self):
        rows = list(lab.results(comparison()))
        for r in rows:
            self.assertEqual(r['over_native'], 1 if r['target'] == 'native' else 2)
            self.assertEqual(r['over_production'], 1 if r['candidate'] == 'production' else 0.8)
            self.assertEqual(r['instructions'], 1)
        self.assertTrue(all(r['instructions'] is None for r in lab.results(document())))

    def test_bad_assembly_or_target_grid(self):
        for change in (lambda t: t.pop('native'), lambda t: t['native']['samples'].pop(),
                       lambda t: t['native'].update(rustflags='wrong'),
                       lambda t: t['x86-64']['assembly']['direct'].clear(),
                       lambda t: t['native']['assembly']['direct']['probe_9_f32_forward'].update(calls=-1)):
            doc = comparison()
            change(doc['targets'])
            with self.assertRaises(ValueError):
                lab.validate(doc)

    def test_assembly_syntax(self):
        asm = """probe_a:
    vfmadd231ps %zmm1, %zmm2, %zmm3
    vaddss 8(%rsp), %xmm1, %xmm2
    vpermilps $1, %ymm1, %ymm2
    callq foo
    retq
.Lfunc_end0:
    .set probe_b, probe_a
_probe_c:
    fmla.4s v1, v2, v3
    fadd v2.2d, v2.2d, v2.2d
    ldr q0, [sp, #16]
    ret
    .cfi_endproc
"""
        a, b, c = lab.plan_asm.summarize(asm, ['probe_a', 'probe_b', 'probe_c']).values()
        self.assertEqual(a, b)
        self.assertEqual(a, dict(instructions=5, calls=1, xmm=1, ymm=1, zmm=1, scalar_fp=1,
                                 packed_fp=1, stack_refs=1, shuffles=1, neon=0))
        self.assertEqual((c['instructions'], c['neon'], c['packed_fp'], c['stack_refs']), (4, 3, 2, 1))
        with self.assertRaises(ValueError):
            lab.plan_asm.summarize(asm, ['probe_missing'])

    def test_collect_pairs_across_targets(self):
        doc = comparison()
        meta = doc['metadata']
        targets = {k: dict(rustflags=v['rustflags'], features=v['features'])
                   for k, v in doc['targets'].items()}
        launches = []
        built = {}

        def build(work, target, binary, plan, backend, flags, archive):
            key = target.name
            name = binary.name.removeprefix(key + '-')
            self.assertEqual(flags, lab.TARGETS[key])
            built[binary] = key
            return doc['targets'][key]['assembly'][name]

        def measure(binary, name, trial, reference):
            self.assertEqual(reference, 'sse')
            self.assertEqual(len(built), len(targets) * len(doc['variants']))
            key = built[binary]
            launches.append((key, name))
            return [r for r in doc['targets'][key]['samples']
                    if r['implementation'] == name and r['trial'] == trial + 1]

        with TemporaryDirectory() as tmp, patch.object(lab, 'build', build), \
                patch.object(lab, 'measure', measure), patch.object(lab, 'fingerprint', return_value=meta['source']), \
                patch('builtins.print'):
            lab.collect(doc['sizes'], 2, meta, Path(tmp), targets)
            stored = json.loads(next(Path(tmp).glob('lab-*.json')).read_text())
        self.assertEqual(lab.validate(stored), lab.validate(doc))
        self.assertEqual(launches[:len(built)], launches[len(built):][::-1])
