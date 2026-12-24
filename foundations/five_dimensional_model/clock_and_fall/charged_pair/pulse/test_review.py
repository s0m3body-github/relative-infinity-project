"""Checks on the additional two-clock diagnostic, separate from the frozen score."""

import unittest
import numpy as np

from . import review, solve


class RecordTransfer(unittest.TestCase):
    def test_outgoing_sign_and_geometry(self):
        # Construct a smooth compact outgoing dipole directly, without the solver.
        t = np.linspace(0, 4, 4097)
        for v in (1, 0.8):

            def clock(r, mu):
                x = t - r / v
                f = np.maximum(0, x * (1 - x))
                return -mu / r * (f**4 / r + 4 * (1 - 2 * x) * f**3 / v)

            first = clock(2, 1)
            second = clock(1.5 * np.sqrt(2), 1 / np.sqrt(2))
            prediction = review.transfer(t, first, v)
            self.assertTrue(np.all(prediction[t < 2.12 / v] == 0))
            self.assertLess(
                review.peak(prediction - second) / review.peak(second), 3e-5
            )

    def test_unseen_source_with_and_without_support(self):
        # A nonperiodic input outside the oscillator library.
        t = np.linspace(0, 4, 1025)
        for mode, v in (("supported", 1), ("unsupported", 0.8)):
            q = t * np.exp(-2 * t) * np.cos(t * t)
            records = solve.reference(t, q, 0.75, 3, v, mode)
            errors = review.two_clocks(t, records["clock"], records["slant_clock"])
            self.assertLess(errors[str(v)], 0.001)
            self.assertGreater(errors["0.8" if v == 1 else "1"], 0.01)

    def test_uninformative(self):
        t = np.linspace(0, 4, 65)
        with self.assertRaises(ValueError):
            review.two_clocks(t, 0 * t, 0 * t)

    def test_timing_without_emitter(self):
        t = np.linspace(0, 4, 1025)
        for lag in (0, 0.012, 0.12, 0.213):
            pulse = t * np.exp(-100 * (t - 1) ** 2)
            observed = np.interp(t - lag, t, pulse, left=0)
            fit, residual = review.fit_lag(t, pulse, observed)
            self.assertAlmostEqual(fit, lag, places=9)
            self.assertLess(residual, 1e-9)
        fields = solve.reference(t, t * np.exp(-t * t), 0.75, 3, 1, "supported")
        offset = review.electric_offset(t, fields["axial"], fields["oblique"])
        self.assertLess(abs(offset), 0.0001)

    def test_one_offset_shared_by_both_receivers(self):
        t = np.linspace(0, 4, 1025)
        fields = solve.reference(t, t * np.exp(-t * t), 0.75, 3, 1, "supported")
        for dt in (-1 / 32, 1 / 32):
            scores = review.shifted_scores(t, fields, dt)
            self.assertLess(abs(scores["offset"] - dt), 0.0001)
            self.assertLess(scores["electric_timing"]["1"], 0.001)
