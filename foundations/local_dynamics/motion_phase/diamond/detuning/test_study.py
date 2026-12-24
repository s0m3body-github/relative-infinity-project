"""Regression checks for the measured frequency split and the perturbative law."""

import unittest

import numpy as np

from ..model import populations
from .chevrons import HERE, TARGET, at, best_centre, prediction
from .closure import population_bounds
from .tolerance import expansion


class DetuningStudy(unittest.TestCase):
    def test_scored_negative_side_never_enters_mirror_prediction(self):
        with np.load(HERE / "chevrons.npz") as data:
            t = data["pulse_ns"]
            z = data["signal"][:, :, (t >= 130) & (t <= 1990)]
        c = best_centre(z[::2])
        held = z[1::2]
        before = prediction(held, c, TARGET, "mirror")
        edited = held.copy()
        edited[:, (2 * (TARGET - 2860)).astype(int), :] = 0
        np.testing.assert_array_equal(prediction(edited, c, TARGET, "mirror"), before)
        self.assertTrue(np.all(at(edited, TARGET) == 0))

    def test_quadratic_response_against_independent_complex_evolution(self):
        p = [4.2, 1.3, 0, 2.1, 0.04]
        times = np.array([0.04, 0.2, 0.44])
        base, slope = expansion(p, times)
        for delta in [-0.15, 0.15]:
            p[2] = delta
            y = populations(p, times, [])[0]
            for t, err, quad in zip(times, y - base, y - base - delta**2 * slope):
                first, second = population_bounds(str(delta), str(t))
                self.assertLess(abs(err), float(first))
                self.assertLess(abs(quad), float(second))
