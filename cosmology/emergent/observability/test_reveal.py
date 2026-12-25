import unittest
from . import reveal


class BlindScore(unittest.TestCase):
    def test_limit_is_inclusive(self):
        self.assertEqual(reveal.decide(1., 1., 2.), "pass")
        self.assertEqual(reveal.decide(2., 1., 2.), "open")
        self.assertEqual(reveal.decide(-4., 1., 2.), "miss")

    def test_uncertain_mesh(self):
        self.assertFalse(reveal.converging(1e-5, 2e-5))
        self.assertTrue(reveal.converging(1e-14, 2e-14))

    def test_remix_via_port(self):
        # The difference port is 1-2p-2ih and is multiplied by -i.
        a, b = reveal.copies(.8, -1)
        self.assertAlmostEqual(a.real, .8)
        self.assertAlmostEqual(a.imag, -.4)
        self.assertAlmostEqual(b.real, .1)
        self.assertAlmostEqual(b.imag, -.3)
