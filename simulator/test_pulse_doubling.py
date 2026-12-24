import unittest
from fractions import Fraction as Q
from itertools import product

from foundations.local_dynamics.motion_phase.doubling import analysis, fixture


class DoubledPulse(unittest.TestCase):
    def test_distinct_trials_remove_shot_bias(self):
        for p in (Q(1, 5), Q(1, 2), Q(4, 5)):
            expectation = Q(0)
            for outcomes in product((0, 1), repeat=4):
                k = sum(outcomes)
                estimate = Q(4 * k * (4 - k), 4 * 3)
                expectation += p**k * (1 - p) ** (4 - k) * estimate
            self.assertEqual(expectation, analysis.doubled(p))

    def test_survival_quadrature_in_a_repeated_unitary(self):
        # a=(1+2i)/3, b=2/3 gives an exactly normalized SU(2) column.
        ar, ai, b = Q(1, 3), Q(2, 3), Q(2, 3)
        x = b * b
        self.assertEqual(ar**2 + ai**2 + x, 1)
        self.assertEqual((2 * b * ar) ** 2, analysis.doubled(x) - 4 * x * ai**2)
        self.assertLess((2 * b * ar) ** 2, analysis.doubled(x))

    def test_held_out_targets_cannot_set_the_prediction(self):
        groups = fixture.camera_records()
        predictions = {
            use_gain: list(fixture.measurements(groups, transfer=use_gain))
            for use_gain in (False, True)
        }
        for t in groups:
            if t > 1:
                groups[t] = [(loaded, loaded) for loaded, after in groups[t]]
        for use_gain, before in predictions.items():
            after = list(fixture.measurements(groups, transfer=use_gain))
            self.assertEqual([r[:3] for r in before], [r[:3] for r in after])
            self.assertTrue(all(r[3] == 0 for r in after))
            self.assertEqual(len(before), 2)
            self.assertTrue(
                all(0 < abs(2 * t - T) <= Q(".005") for t, T, p, o in before)
            )
