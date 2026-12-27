"""Check the launch, local defect and interventions independently of the final yield."""
import unittest
import numpy as np
from . import node as b
from . import phase as p
from . import collision as c


class Channels(unittest.TestCase):
    def test_defect(self):
        for u in (-2, 1, 4):
            r = b.defect(.55, u)
            self.assertLess(r["elsewhere"], 1e-10)
            self.assertGreater(r["triple"], 1e-5)
            self.assertLess(r["odd"], 1e-10)
            self.assertGreater(r["adjacent"], 1e-5)

    def test_even_and_odd(self):
        a, checks = b.clean(128, .55, 11)
        self.assertLess(checks["forbidden"], 1e-12)
        for sign in (-1, 1):
            z = (a+sign*p.reflect(a))/np.sqrt(2)
            r = c.read(z, -2, 1, c.orbitals(128, -2), 16)
            self.assertAlmostEqual(r["norm"], 1.)
            self.assertLess(r["contact"]+r["projected"], 1e-15)
            self.assertLess(r["exchange"], 1e-10)

    def test_points(self):
        base = c.diagonal(128, -2.)
        for change, count in (("plain", 0), ("triple", 1), ("up", 6), ("down", 6)):
            self.assertEqual(np.count_nonzero(b.potential(128, change)-base), count)

    def test_propagator(self):
        a = p.launch(64, .4, 3.)
        z = c.propagate(a, -2, 1, [4.])[0][0]
        y = b.evolve(a, b.potential(64, "plain"), [4.])[0][0]
        self.assertLess(np.linalg.norm(z-y), 1e-12)
        x = b.evolve(a, b.potential(64, "triple"), [4.])[0][0]
        self.assertLess(np.linalg.norm(z-p.reflect(z)-x+p.reflect(x)), 1e-12)
        self.assertGreater(np.linalg.norm(z-x), 1e-10)
