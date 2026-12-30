from fractions import Fraction as F
import unittest
from math import comb
from . import mix, probe


class DesignTests(unittest.TestCase):
    def test_positions(self):
        for n in range(1, 10):
            for m, law in enumerate(mix.columns(n)):
                self.assertEqual(sum(comb(n, k)*v for k, v in enumerate(law)), 1)
            for p in (F(1, 32), F(7, 128), F(1, 8)):
                w = mix.coin(n, p*8)
                self.assertEqual(mix.law(n, w), [p**k*(1-p)**(n-k) for k in range(n+1)])

    def test_support(self):
        for n in (1, 2, 4):
            for p in (F(1, 32), F(1, 8)):
                w = mix.coin(n, p*8)
                for slope in (F(1, 4), F(1), F(2)):
                    a, leaf = mix.oracle(n, w, slope, F(0))
                    self.assertEqual(slope*a-mix.dot(leaf, mix.law(n, w)), probe.value(n, p, slope))

    def test_optimum(self):
        for n in (1, 2, 4):
            for known in (False, True):
                result = mix.solve(n, known)
                if known:
                    self.assertLess(result["ceiling"], probe.TARGET)
                else:
                    mix.certify(n, known, result)
                    self.assertGreater(result["value"], 0)

    def test_passive(self):
        for n in (8, 12, 16):
            self.assertLess(mix.solve(n, True)["ceiling"], probe.TARGET)
        self.assertNotIn("ceiling", mix.solve(17, True))
