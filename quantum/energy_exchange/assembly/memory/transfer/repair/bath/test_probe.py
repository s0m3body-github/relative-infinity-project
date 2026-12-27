"""What reaches the actual spin detector and isolated reference after a return?"""
from fractions import Fraction as F
from unittest import TestCase
from . import probe as p


class Probe(TestCase):
    def test_return(self):
        for v in (F(0), F(1, 4), F(1, 3)):
            x = F(1, 10009)
            u = p.flight(v, x, 0., 0.)
            f, _ = p.read(u)
            self.assertAlmostEqual(f, .5 if v == F(1, 3) else 1.)
            self.assertAlmostEqual(p.copy(u, 6, "Z")[0], f)

    def test_isolated(self):
        for v in (F(0), F(1, 3)):
            u = p.flight(v, F(1, 10009), 0., -p.pi)
            for x in p.read(u):
                self.assertAlmostEqual(x, 1.)

    def test_backwards(self):
        u = p.flight(F(0), F(1, 10009), .15, .12)
        self.assertAlmostEqual(p.inverse_error(u), 0.)
