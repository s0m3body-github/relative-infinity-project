"""Check a periodic counterexample and ordinary second-order controls."""
import unittest
from .spectrum import circular,summary


class Oscillation(unittest.TestCase):
    def test_exact_cycle(self):
        for v in ([1,1,-1,-1]*60,[-1,-1,1,1]*23):
            self.assertEqual(circular(v),(1,1))
            self.assertEqual(summary(v)[0],1)

    def test_inactive(self):
        self.assertEqual(circular([2]*300),(0,0))
        self.assertEqual(summary([0]*300)[:3],[0,0,0])

    def test_zero_covariances(self):
        self.assertAlmostEqual(circular([1,-1]+[0]*20)[1],.25)
