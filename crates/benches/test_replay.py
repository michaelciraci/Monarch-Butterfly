import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import regressions
import replay
import sweep


class ReplayTests(unittest.TestCase):
    def test_original_batches(self):
        for name, start in [('avx_backend', 121), ('avx_fma', 151)]:
            sizes = list(range(start, start + 20))

            def build(source, target, binary, batch, flags, triple=None):
                self.assertEqual(batch, sizes)
                self.assertEqual(flags, 'flags for ' + name)
                binary.write_text(source.name)

            def measure(binary, implementation, trial, reference='auto'):
                self.assertEqual(reference, 'auto')
                ns = 120 if binary.read_text() == 'new' else 100
                for n in sizes:
                    for p in ('f32', 'f64'):
                        for d in ('forward', 'inverse'):
                            yield dict(implementation=implementation, size=n, precision=p, direction=d,
                                       trial=trial + 1, monarch_ns=ns, rustfft_ns=80)

            with self.subTest(name=name), TemporaryDirectory() as tmp, \
                    patch.object(replay, 'command', return_value=''), \
                    patch.object(replay, 'backend_flags', lambda name, flags: 'flags for ' + name), \
                    patch.object(replay, 'prepare', side_effect=lambda src, dst: src), \
                    patch.multiple(sweep, build=build, measure=measure), redirect_stdout(io.StringIO()):
                out = Path(tmp)
                replay.replay(Path('new'), Path('old'), name, sizes, 8, out)
                self.assertEqual((out / name).read_text(), 'new')
                self.assertEqual((out / ('previous_' + name)).read_text(), 'old')
                doc = json.loads((out / 'results.json').read_text())
                cases = list(sweep.focused_comparison(doc))
                self.assertEqual(len(cases), 80)
                self.assertTrue(all(r == (1.2, 1, 1.5) and count == 8 for _, r, count in cases))

    def test_reject_missing_fma(self):
        cfg = 'target_arch="x86_64"\ntarget_feature="avx"'
        with patch.object(regressions, 'command', return_value=cfg), self.assertRaisesRegex(ValueError, 'avx_fma'):
            replay.replay(None, None, 'avx_fma', [169], 8, None)
