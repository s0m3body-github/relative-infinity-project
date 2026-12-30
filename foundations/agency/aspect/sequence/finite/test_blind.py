from fractions import Fraction as F
import unittest
from . import blind as b


class BlindTests(unittest.TestCase):
    def test_pair(self):
        for length in (4, 8, 32):
            for e in b.NOISE.values():
                law = b.sparse(length, e)
                self.assertEqual(sum(law), 1)
                self.assertEqual(sum(i*x for i, x in enumerate(law)), e*length)
                self.assertEqual(law[2], F(length*(length-1), 2)*e**2)
                for r in (F(0), b.RATE, F(1)):
                    self.assertEqual(b.counts(length, law, r), b.deal(length, law, r))
        with self.assertRaises(ValueError):
            b.sparse(32, F(1, 2))

    def test_trigger(self):
        for n in (16, 32):
            e = F(1, 100)
            k, w, p, a = b.trigger(e, n, 25)
            self.assertGreater(k, 0)
            self.assertTrue(0 <= w <= 1)
            self.assertEqual(a, b.TARGET)
            self.assertGreaterEqual(p, b.minimum(e, n, a))

    def test_budget(self):
        runs, m, size, power = b.design()
        self.assertLessEqual(size, F(1, 100))
        self.assertGreaterEqual(power, F(95, 100))
        self.assertGreater(1-(1-b.base(m-2))**runs, F(1, 100))
        self.assertLess(1-(1-b.minimum(F(1, 100), 32, b.TARGET))**(runs-1), F(95, 100))
