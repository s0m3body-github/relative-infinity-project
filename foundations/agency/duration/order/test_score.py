import unittest
from . import score as s
from . import readout as r


def row(i, size, rt, answer=0):
    return r.Trial(1, i, 'CM', size, 1, 0, 400, rt, answer, True, True)


class Scoring(unittest.TestCase):
    def test_match_cardinality_before_distance(self):
        z = [row(1, 2, 20), row(2, 2, 25), row(3, 6, 12), row(4, 6, 21)]
        self.assertEqual(s.match(z, 8), ((0, 2), (1, 3)))
        self.assertEqual(s.match(z, 7), ((0, 3),))

    def test_match_ties_use_order_never_report(self):
        for value in (0, 1000):
            z = [row(1, 2, 20), row(2, 6, 23, value), row(3, 6, 17, 1000-value)]
            self.assertEqual(s.match(z, 3), ((0, 1),))
            self.assertEqual(s.match(z, 2), ())

    def test_matched_signed(self):
        z = [row(1, 2, 100, 140), row(2, 6, 100, 150)]
        self.assertIsNone(s.match_effect(z, 5)['effect'])
        from dataclasses import replace
        z.extend([replace(z[0], order='MC'), replace(z[1], order='MC', irt=155)])
        self.assertEqual(s.match_effect(z, 5)['effect'], -5)

    def test_improvement_sign(self):
        scores = s.loss([10., 11., 9.], [{m: (9. if m=='second' else 0.)
                                         for m in r.MODELS} for _ in range(3)])
        self.assertEqual(scores['models']['second']['bias'], 1.)
        self.assertEqual(scores['gains']['storage']['mean'], 9.)

    def test_identical_trials(self):
        self.assertEqual(s.interval([8., 8., 8.])['interval'], [8., 8.])
