"""Counterexamples to equating local coincidence with durable capture."""
import unittest
import numpy as np
from . import collision as c


class Waves(unittest.TestCase):
    def test_pair(self):
        for u in (-2, 2):
            z = c.two(256, 24, u, np.pi/2)
            self.assertLess(z["initial"], 1e-10)
            self.assertLess(z["drift"], 1e-10)
            self.assertGreater(z["peak"], z["initial"]+1e-5)

    def test_translation_reduction(self):
        for u in (-2, 2):
            e = c.full_check(10, u)
            self.assertLess(e, 1e-10)

    def test_projection(self):
        for u in (-3, 3):
            phi, E, tail = c.orbitals(128, u)
            self.assertLess(tail, 1e-12)
            self.assertTrue(np.allclose(np.sum(abs(phi)**2, axis=0), 1.))
            self.assertAlmostEqual(E[0], np.sign(u)*5.)
            self.assertAlmostEqual(E[64], u)
            for i in (0, 17, 64):
                x = np.exp(2j*np.pi*i/128)
                a = phi[:, i]
                y = -(1+x)*np.roll(a, 1)-(1+1/x)*np.roll(a, -1)
                y[0] += u*a[0]
                self.assertLess(np.linalg.norm(y-E[i]*a), 1e-10)

    def test_mirror(self):
        p = c.run(128, 12, -2, 2, "hit", True)
        q = c.run(128, 12, 2, 2, "hit", True)
        for z in (p, q):
            self.assertFalse(z["flags"])
        for x, y in zip(p["trace"], q["trace"]):
            self.assertAlmostEqual(x["separated"], y["separated"])
            self.assertAlmostEqual(x["energy"], -y["energy"])
