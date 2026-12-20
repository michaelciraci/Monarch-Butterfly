import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import plan_eval
from test_plan_lab import document


class PlanEvaluation(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        (self.directory / 'lab-a.json').write_text(json.dumps(document()))

    def test_single_length_and_candidate_scope(self):
        data = list(plan_eval.cases(self.directory))
        self.assertEqual(len(data), 4)
        for base, options in data:
            self.assertEqual(base['size'], 24)
            self.assertEqual([r['height'] for r in options], [2, 3, 4, 6])
        rows = list(plan_eval.evaluate(data, 'size'))
        self.assertEqual(len(rows), 8)
        self.assertEqual(rows[0]['over_best'], 1.25)
        self.assertEqual(rows[1]['selected'], 'mixed-4')
        self.assertEqual(rows[1]['over_best'], 1)

    def test_holdout_excludes_all_replicas(self):
        base, options = next(plan_eval.cases(self.directory))

        def sample(cpu, preferred):
            return dict(base, cpu=cpu), [
                dict(r, over_production=0.7 if r['height'] == preferred else 1.2)
                for r in options]

        for preferred in (6, 4):
            data = [sample('A', preferred)] * 4 + [sample('B', 6)]
            rows = [r for r in plan_eval.evaluate(data, 'cpu') if r['model'] == 'held-out']
            self.assertEqual([r['selected'] for r in rows[:4]], ['mixed-6'] * 4)
            self.assertEqual(rows[-1]['selected'], f'mixed-{preferred}')

    def test_holdout_groups_all_directions_and_precisions(self):
        data = list(plan_eval.cases(self.directory))
        for _, candidates in data:
            for candidate in candidates:
                if candidate['height'] == 6:
                    candidate['over_production'] = 0.5
        base, options = data[0]
        other = [dict(r, size=48, height=h, width=w, factor_sum_h=sh,
                      factor_sum_w=sw, candidate=f'mixed-{h}', over_production=t)
                 for r, (h, w, sh, sw, t) in zip(options, [
                     (4, 12, 4, 7, 1.1), (12, 4, 7, 4, 0.8)])]
        # These two shapes tie on work, padding and live rows. With no
        # training advantage, keep the zero weights and smaller height.
        data.append((dict(base, size=48), other))
        rows = [r for r in plan_eval.evaluate(data, 'size') if r['model'] == 'held-out']
        self.assertEqual(len(rows), 5)
        self.assertTrue(all((r['pad'], r['live']) == (0, 0) for r in rows[:4]))
        self.assertGreater(rows[-1]['live'], 0)
        self.assertEqual(rows[-1]['selected'], 'mixed-4')

    def test_production_can_win(self):
        base, options = next(plan_eval.cases(self.directory))
        for row in options:
            row['over_production'] = 1.2
        rows = list(plan_eval.evaluate([(base, options)], 'size'))
        self.assertEqual(rows[1]['best'], 'production')
        self.assertEqual(rows[1]['over_best'], 1.2)

    def test_duplicate_and_empty(self):
        (self.directory / 'lab-b.json').write_text(json.dumps(document()))
        with self.assertRaisesRegex(ValueError, 'duplicate run'):
            list(plan_eval.cases(self.directory))
        with self.assertRaisesRegex(ValueError, 'no lengths'):
            list(plan_eval.evaluate([], 'size'))
