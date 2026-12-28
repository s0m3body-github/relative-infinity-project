from fractions import Fraction as F
import unittest

from . import inherit as h


class Replacement(unittest.TestCase):
    def test_cells(self):
        self.assertEqual(len(h.CODES),15)
        result = h.compare(F(1,2))
        self.assertEqual(result["event"],F(9,1024))
        self.assertEqual(result["scores"][0],F(847,1152))
        self.assertEqual(result["scores"], sorted(set(result["scores"])))
        self.assertEqual(result["replay"],result["scores"][0])

    def test_connection(self):
        same = h.compare(F(0))
        contrary = h.compare(F(1))
        self.assertEqual(same["scores"],contrary["scores"])
        self.assertEqual(same["scores"][0],F(1801,2304))
        self.assertGreater(same["scores"][0],h.compare(F(1,2))["scores"][-1])
