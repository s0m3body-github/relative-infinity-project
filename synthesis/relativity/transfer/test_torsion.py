"""Conservation, support and a physical reading for the finite angular field."""

import unittest
import numpy as np
from . import torsion as t


class Torsion(unittest.TestCase):
    def test_static(self):
        for power in [1, 2, 3]:
            g = t.geometry(128, 0.32, power, "stress")
            self.assertLess(g["spread"], 1e-9)
            # Each node's velocity equals j/I plus the cumulative shift.
            j = np.zeros(129)
            j[0], j[-1] = 1.0, -1.0
            shift = np.r_[np.cumsum(g["link"][::-1])[::-1], 0.0]
            m = t.spin.solve(g["r"], g["m"], shift + j / g["inertia"])
            np.testing.assert_allclose(m.shift, shift, atol=2e-10)
            np.testing.assert_allclose(m.flux, np.r_[np.ones(128), 0], atol=2e-10)

    def test_two(self):
        # One spring. The difference equation is a harmonic oscillator.
        n = 32
        g = t.geometry(1, 0.2, 2, "stress")
        z = t.evolve(g, 0.7, np.array([1.0]), n)
        k = t.springs(g, 0.7)[0]
        x = 1 - 0.5 * k * g["dt"] ** 2 * (np.sum(1 / g["inertia"]) + g["link"][0])
        delta = np.arccos(x)
        exact = np.sin(delta * np.arange(n)) * g["dt"] / np.sin(delta)
        np.testing.assert_allclose(z["coordinate"], -g["link"][0] * exact, atol=1e-11)
        np.testing.assert_allclose(z["incoming"], z["coordinate"], atol=1e-11)

    def test_reference_frame(self):
        rng = np.random.default_rng(42)
        shifts = rng.normal(size=(70, 13))
        edges = rng.normal(size=(71, 12))
        phase = rng.normal(size=(71, 13))

        def loop(a, b):
            return t.read_incoming(a, b)

        np.testing.assert_allclose(
            loop(shifts, edges),
            loop(shifts + np.diff(phase, axis=0), edges + np.diff(phase, axis=1)),
            atol=2e-12,
        )

    def test_no_advance(self):
        for law in t.LAWS:
            z = t.run(128, 32, 1, 80, 1, law)
            self.assertEqual(z["pre_signal"], 0)
            self.assertGreater(z["early_coordinate"], 0)
            self.assertLess(z["energy_error"], 5e-11)
            self.assertLess(z["loop_error"], 5e-11)
            self.assertLess(z["spin_error"], 5e-11)
            self.assertGreater(z["stability_margin"], 0.0)
        with self.assertRaises(ValueError):
            t.reduce([])
