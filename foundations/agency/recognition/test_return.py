"""Read the terminal pair only after local propagation."""
from fractions import Fraction as F
import unittest
from . import returning as r


class Returns(unittest.TestCase):
    def test_examples(self):
        for b in (0, 1, 4, 8):
            row = r.evaluate(b, "mix0")
            self.assertFalse(row["flags"])
            self.assertEqual(F(row["success"]), 1-F(1, 2 << b))
            self.assertAlmostEqual(row["info"]["joint"], 1-2**-b)
            self.assertEqual(row["info"]["word_answer"], 0)

    def test_cut(self):
        a = r.evaluate(4, "common")
        self.assertEqual(a["success"], "31/32")
        self.assertEqual(a["intervention"], 0)
        self.assertEqual(r.evaluate(4, "mix0")["intervention"], 1)

    def test_asymmetry(self):
        a = r.evaluate(4, "constant")
        self.assertAlmostEqual(a["info"]["sensory"], 15/16)
        self.assertGreater(a["info"]["word_given_orientation"], 0)
        self.assertEqual(a["info"]["word_answer"], 0)
        self.assertEqual(r.evaluate(4, "known")["success"], "1/2")
        self.assertEqual(r.evaluate(4, "blank")["success"], "1/2")
