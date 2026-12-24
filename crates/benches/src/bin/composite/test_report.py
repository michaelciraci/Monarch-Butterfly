import io
import unittest
from contextlib import redirect_stdout

from report import report


def sample(name, first, time, trial=1):
    return dict(size=1024, precision='f32', direction='Forward', algorithm=name,
                first=first, second=1024 // first, trial=trial,
                monarch_ns=time, rustfft_ns=100)


class ReportTests(unittest.TestCase):
    def render(self, rows):
        result = io.StringIO()
        with redirect_stdout(result):
            report(rows)
        return result.getvalue()

    def test_matched_controls(self):
        text = self.render([sample('cooley-tukey', 16, 200),
                            sample('cooley-tukey', 32, 100),
                            sample('batch-cooley-tukey', 16, 150),
                            sample('blocked-cooley-tukey', 32, 110),
                            sample('simd-cooley-tukey', 16, 90),
                            sample('thin8', 8, 80)])
        self.assertIn('batch | 1 | 1 | 0.750 | 1.500', text)
        self.assertIn('blocked | 1 | 0 | 1.100 | 1.100', text)
        self.assertIn('simd | 1 | 1 | 0.450 | 0.900', text)
        self.assertIn('thin8 | 1 | 1 | 0.800 | 0.800', text)

    def test_invalid_trials(self):
        one = sample('cooley-tukey', 32, 100)
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            self.render([one, one])
        with self.assertRaisesRegex(ValueError, 'incomplete'):
            self.render([one, sample('thin8', 8, 80, trial=2)])
