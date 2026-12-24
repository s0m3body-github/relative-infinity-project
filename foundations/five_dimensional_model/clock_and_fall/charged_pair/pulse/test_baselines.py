"""Unknown common latency and two genuinely reserved clock records."""

import unittest
import numpy as np
from . import baselines as b, modes, solve


class MultiSite(unittest.TestCase):
    def test_projection_does_not_change_fields(self):
        args = (64, 0.75, 3, 4, 0.8, "flexible", 2, "fourth", 5.0, 1.0)
        w = modes.run(*args)
        y = modes.run(*args, sites=b.SITES)
        self.assertEqual(w["traces"], y["traces"])
        self.assertEqual(y["sites"][0][0], w["traces"]["oblique"])
        self.assertEqual(y["sites"][0][1], w["traces"]["slant_clock"])
        self.assertEqual(len(y["sites"]), 4)
        with self.assertRaises(ValueError):
            modes.run(*args, sites=(1.61,))

    def test_frozen_speed_and_delay(self):
        t = np.linspace(0, 4, 1025)
        for v in b.SPEEDS:
            q = t * np.exp(-t) * np.cos(5 * t)
            u = 0.2 * q * np.sin(6 * t)
            fields = b.continuum(t, q, u, 0.625, 4, v, "flexible")
            for shift in (-1 / 32, 1 / 32):
                data = b.acquire(
                    t,
                    fields,
                    0.0,
                    np.zeros((10, len(t))),
                    np.zeros(4),
                    shift,
                    "constant",
                )
                fit = b.infer(*data)
                self.assertEqual(fit["speed"], v)
                self.assertLess(abs(fit["delay"] - shift), 0.0001)
                self.assertLess(max(fit["held"]), 0.002)
                data[-1][2:] *= -1
                bad = b.infer(*data)
                self.assertEqual(fit["speed"], bad["speed"])
                self.assertEqual(fit["delay"], bad["delay"])
                self.assertGreater(min(bad["held"]), 1.8)

    def test_lag_error_grid_vs_direct(self):
        rng = np.random.default_rng(42)
        x, y = rng.normal(size=(2, 257))
        x[0] = 0
        t = np.linspace(0, 4, len(x))
        lag = np.linspace(0, 1.3, 217)
        errors = b.cost(x, y, lag / t[1])
        direct = [
            np.sum((np.interp(t - d, t, x, left=0) - y) ** 2) / np.sum(y * y)
            for d in lag
        ]
        np.testing.assert_allclose(errors, direct, atol=2e-13, rtol=0)

    def test_shared_clock_channel(self):
        z = b.simulate(64, "field", 0.5625, 4, 5, 0.9, 2, draws=1)
        self.assertLess(z["energy_error"], 1e-8)
        self.assertEqual(len(z["scores"]), len(b.CONDITIONS) * len(b.NOISE))

    def test_collection_guards(self):
        from . import distance as d

        self.assertEqual(len(d.cells(512, "rigid")), 32)
        with self.assertRaises(ValueError):
            d.panel(512, "rigid", [])
        with self.assertRaises(ValueError):
            d.combine("baselines", [])
        # A tie must not be credited as a correct speed.
        x = dict(
            speed=0.8,
            costs=[0.0, 0.0, 1.0, 1.0],
            first=0.8,
            fixed=0.8,
            delay=0.0,
            true_delay=0.0,
            held=[0.0, 0.0],
            signed=[0.0, 0.0],
            offsets=[0.0] * 4,
            true_offsets=[0.0] * 4,
        )
        scores = d.summary([x], 0.8)
        self.assertEqual(scores["correct"], 0)
        self.assertEqual(scores["ties"], 1)
