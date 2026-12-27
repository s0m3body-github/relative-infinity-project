"""An identical known momentum does not get better with practice."""
import unittest
import numpy as np
from . import survival as s


class Survival(unittest.TestCase):
    def test_decoupled(self):
        for u in (-2, 2):
            z, _ = s.factors(64, 256, u, .5)
            self.assertAlmostEqual(abs(z[32]), 1.)
            self.assertLess(abs(z[0]), 1.)
            self.assertAlmostEqual(s.history(z[:1], z[:1], 3)["next"], abs(z[0])**2)

    def test_selection(self):
        z = np.sqrt([.25, .75])
        row = s.history(z, z[::-1], 1)
        self.assertAlmostEqual(row["through"], .5)
        self.assertAlmostEqual(row["next"], .625)
        self.assertAlmostEqual(row["switch"], .375)
        self.assertAlmostEqual(s.history(z, z[::-1], 0)["increase"], .125)
        self.assertAlmostEqual(row["increase"], .075)

    def test_tail_normalization(self):
        z, b = s.factors(8192, 256, -2, .5)
        m = 10000
        self.assertLess(abs(s.history(z, b, m)["through"]/s.tail(m, .5)-1), .002)

    def test_sign_and_fresh(self):
        for tau in (.25, 2.):
            a, b = s.factors(256, 256, 2, tau)
            c, d = s.factors(256, 256, -2, tau)
            self.assertLess(np.max(abs(a-c.conj())), 1e-12)
            self.assertLess(np.max(abs(b-d.conj())), 1e-12)
            x = s.history(a, b, 5)
            self.assertAlmostEqual(x["next"], x["fresh"])
            self.assertAlmostEqual(x["next"], x["dephased"])
            self.assertLess(x["through"], x["next"])

    def test_coordinate(self):
        for u in (-1, 4):
            self.assertLess(s.coordinate(u, 1., 256)["error"], 1e-10)
