from fractions import Fraction as Q
import unittest

from foundations.local_dynamics.motion_phase.polarization import (
    closure,
    monitor,
    selection,
)


class ExchangeClosure(unittest.TestCase):
    def test_scalar_intensity_fails_at_finite_area(self):
        linear = closure.population_interval("1/4", 0)
        circular = closure.population_interval("1/4", 1)
        self.assertGreater(linear[0] - circular[1], Q("0.12"))
        for lo, hi in (linear, circular):
            self.assertLessEqual(hi - lo, Q("1e-9"))
            self.assertTrue(0 <= lo <= hi <= 1)

    def test_number_state_scaling_vacuum_and_time_reversal(self):
        self.assertEqual(closure.population_interval("1/3", 1, 0), (0, 0))
        self.assertEqual(closure.population_interval(0, 1, 2), (0, 0))
        for turns, n in (("1/8", 4), ("-1/4", 1)):
            left = closure.population_interval(turns, "2/5", n)
            right = closure.population_interval("1/4", "2/5")
            self.assertLessEqual(max(left[0], right[0]), min(left[1], right[1]))

    def test_target_cannot_calibrate_its_own_prediction(self):
        rows = selection.readings()
        expected = closure.rate_closure(rows)
        for r in rows:
            if (r["axis"], r["q"]) == ("x", "-1"):
                r["effective_khz"] = "0"
        self.assertEqual(closure.rate_closure(rows), expected)
        for a, b in zip(closure.rate_closure(rows, "hyperfine"), expected):
            self.assertAlmostEqual(a, b, places=12)

    def test_independent_monitor_normalization_and_derivatives(self):
        from math import exp

        rows = [
            r
            for r in selection.readings()
            if (r["axis"], int(r["q"])) != monitor.TARGET
        ]
        units = dict.fromkeys(monitor.CHANNELS, 1)
        fixed, _, grads = monitor.monitored_rate(rows, units)
        self.assertAlmostEqual(fixed, closure.rate_closure(rows)[0], places=12)
        self.assertAlmostEqual(sum(grads.values()), 0, places=12)
        varied = {k: 1 + (i + 1) / 100 for i, k in enumerate(units)}
        f, se, grads = monitor.monitored_rate(rows, varied)
        other, other_se, _ = monitor.monitored_rate(
            rows, {k: 100 * v for k, v in varied.items()}
        )
        self.assertAlmostEqual(f, other, places=12)
        self.assertAlmostEqual(se, other_se, places=12)
        for k, grad in grads.items():
            plus, minus = varied.copy(), varied.copy()
            plus[k] *= exp(1e-6)
            minus[k] *= exp(-1e-6)
            derivative = (
                monitor.monitored_rate(rows, plus)[0]
                - monitor.monitored_rate(rows, minus)[0]
            ) / 2e-6
            self.assertAlmostEqual(derivative, grad, places=6)
