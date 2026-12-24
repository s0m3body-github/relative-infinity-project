"""Crossing rules must get both the clock rate and the elapsed steps right."""
import unittest
from . import links


class LinkTests(unittest.TestCase):
    def test_domain_reaches_ray(self):
        self.assertTrue(links.domain("once1",6)["through_ray"])
        self.assertFalse(links.domain("once1",12)["through_ray"])
        self.assertFalse(links.domain("once1",12)["covariance_allows_ray"])
        self.assertTrue(links.domain("fixed1",12)["through_ray"])

    def test_double_counted_gate(self):
        x = links.rates("once1",6,.5)
        self.assertAlmostEqual(x["clock"],.6)
        self.assertAlmostEqual(x["clear"],15/16)
        self.assertAlmostEqual(x["speed"],.36*16/15)
        self.assertAlmostEqual(x["private"]*x["clear"]**6,.6)
        self.assertRaises(ValueError,links.rates,"once1",12,.5)

    def test_forward_and_reverse(self):
        for model in ("fixed1","once1","every2","limit"):
            for z in (2,6):
                for mode in links.MEMORY:
                    rates = links.rates(model,z,.4)
                    mean,back = links.matrix(z,rates,mode)
                    fresh = 1/rates["speed"]
                    self.assertAlmostEqual(mean,links.renewal(z,rates,mode),10)
                    self.assertAlmostEqual(back,fresh,10)
                    if mode=="fresh" or (mode in ("links","slowlinks") and rates["clear"]==1.):
                        self.assertAlmostEqual(mean,fresh,10)
                    else:
                        self.assertGreater(mean,fresh)

    def test_weak_slope(self):
        for name in ("once1","every2","limit"):
            for mode in links.MEMORY:
                x = links.weak(name,6,mode)
                self.assertLess(x["error"],2e-6)
                self.assertEqual(len(x["eclipses"]),5)
                self.assertEqual(x["eclipses"][3]["within_two"],mode not in ("private","both"))
