"""Prediction and independence checks for a clock irradiated from rest."""
import unittest
import numpy as np

from simulator.present.field import advance
from .push import Trial, layers, step, ledger, mass, charge, branch, drive
from .radar import reports, fit


class Launch(unittest.TestCase):
    def test_free(self):
        for u in (1., .9):
            c = Trial(8, u=u, g=0)
            x, before, now = layers(c)
            p, a = step(c, before, now)
            np.testing.assert_allclose(p, advance(before[0], now[0], c.h, u), atol=1e-14)
            np.testing.assert_allclose(a, drive(c, x, c.h), atol=1e-13)
            self.assertLess(abs(ledger(c, before, now)["P"]-c.energy), .003)

    def test_prepared_at_rest(self):
        for u in (1., .9):
            c = Trial(32, u=u, energy=0)
            _, before, now = layers(c)
            z = ledger(c, before, now)
            self.assertAlmostEqual(z["P"], 0., places=10)
            self.assertLess(abs(z["Q"]-charge(u, c.a)), .001)
            self.assertLess(abs(z["E"]-mass(u, c.a)), .001)
            self.assertAlmostEqual(branch(u, z["Q"])["a"], c.a, places=3)

    def test_reaction(self):
        c = Trial(16)
        p = np.ones(17, dtype=complex)*.25
        z = np.zeros_like(p)
        w = z.copy()
        w[8] = .5
        a, b = step(c, (p, z), (p, w))
        bare = step(c, (p, z), (p, z))[0]
        self.assertEqual(list(np.flatnonzero(a-bare)), [8])
        self.assertEqual(list(np.flatnonzero(b)), [7, 9])
        self.assertTrue(a[8].real < bare[8].real)
        self.assertTrue(np.allclose(step(Trial(16, mode="one-way"), (p, z), (p, w))[0], bare))

    def test_incoming_energy(self):
        for mode in ("right", "left", "linear", "balanced", "odd"):
            c = Trial(32, mode=mode)
            _, before, now = layers(c)
            z = ledger(c, before, now)
            self.assertLess(abs(z["light"]-c.energy), .0002)
            sign = {"left": -1, "balanced": 0, "odd": 0}.get(mode, 1)
            self.assertLess(abs(z["P"]-sign*c.energy), .0002)

    def test_record_without_trajectory(self):
        # A slab of width four. Charge and speed are never given to the receiver.
        n = 8
        data = []
        prev = np.zeros(257, dtype=complex)
        prev[112:144] = 1
        for tick in range(321):
            now = prev*np.exp(.7j/n)
            data.extend(reports(prev, now, .5, tick, n))
            prev = now
        panel = fit(data, 2, 38)
        self.assertAlmostEqual(panel["width"], 4.)
        self.assertAlmostEqual(panel["v"], 0.)
        # Original control. The two exits sampled zero amplitude, losing phase.
        # The corrected crossing meter must recover .7 in test_shape.py.
        self.assertAlmostEqual(panel["rate"], .35)
        self.assertTrue(all(abs(s["rate"]-(.7 if s["station"] == s["edge"] else 0)) < 1e-10
                            for s in panel["sides"]))
        self.assertIsNone(fit([], 2, 38))

    def test_branch(self):
        for a in (.21, .3, .4, .45):
            for u in (1., .9):
                self.assertAlmostEqual(branch(u, charge(u, a))["a"], a)
                d = 1e-6
                slope = (mass(u, a+d)-mass(u, a-d))/(charge(u, a+d)-charge(u, a-d))
                self.assertAlmostEqual(slope, (1-a*a)**.5, places=7)
