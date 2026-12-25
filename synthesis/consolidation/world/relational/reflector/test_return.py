"""Check the first contact independently of the delayed field update."""
import unittest
from .returns import single


class Cavity(unittest.TestCase):
    def test_no_interaction(self):
        z = single(.01, 128, 0., 32)
        self.assertLess(z["balance"],1.e-5)
        self.assertAlmostEqual(z["right"][0]["energy"], .01, places=9)
        self.assertAlmostEqual(z["right"][0]["clock"],1.,places=7)
        self.assertTrue(all(h["clock"] is None for h in z["left"]))

    def test_reject_original_coarse_mesh(self):
        z = single(.01,512,16.,32)
        self.assertGreater(z["balance"],1.e-5)

    def test_causal_and_radiating(self):
        z = single(.01,512,16.,128)
        self.assertLess(z["balance"],1.e-5)
        self.assertLess(abs(z["isolated_delta"]),1.e-4)
        self.assertGreater(z["causal_margin"],0.)
        self.assertGreater(z["escaped_fraction"],0.)
        self.assertTrue(all(h["clock"] is not None for h in z["left"]))
