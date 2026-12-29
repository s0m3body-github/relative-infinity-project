from fractions import Fraction as F
import unittest

from .rates import infer, reports, alias, mixture, FOUR, observation, words

EXAMPLE = F(3, 4), F(7, 8), F(4, 5), F(499, 500)


class Recover(unittest.TestCase):
    def test_redrawn_masses_stay_exact(self):
        for rate in (F(0), F(7, 8)):
            world = EXAMPLE[0], rate, *EXAMPLE[2:]
            for value in (*observation(world, FOUR, "J"), *words(world, FOUR).values()):
                self.assertIsInstance(value, F)

    def test_four_inputs(self):
        a, d, r, u = EXAMPLE
        for bit in ("J", "D", "M", "MJ"):
            z = infer(bit, reports(EXAMPLE, bit))
            self.assertEqual(z["values"], (a, d, r*r, u*u))
            self.assertTrue(z["valid"])
        self.assertIsNone(infer("C", reports(EXAMPLE, "C"))["values"])

    def test_controls(self):
        for i in range(4):
            q = list(EXAMPLE)
            q[i] = F(0)
            self.assertIsNone(infer("J", reports(tuple(q), "J"))["values"])
        self.assertGreater(mixture(EXAMPLE, "J")["residual"], 0)

    def test_separation(self):
        z = alias(EXAMPLE)
        self.assertGreater(z["distance"], 0)
        self.assertEqual(z["parity"]["D"], z["distance"])
        self.assertEqual(16*z["parity"]["J"], z["distance"])
        self.assertEqual(z["noisy"]["1/2"], F(0))

    def test_preset(self):
        self.assertEqual(observation(EXAMPLE, FOUR, "J"), observation(EXAMPLE, FOUR, "J", preset=True))
