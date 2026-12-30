import unittest
from . import imitate as i


class Copy(unittest.TestCase):
    def test_equal(self):
        a,b=i.perform(1/3**.5)
        self.assertAlmostEqual(a,b)
        self.assertAlmostEqual(a,2*(1+4/3**.5)/3)

    def test_erase(self):
        a,b=i.perform(.6)
        c,d=i.perform(.6,.5,.5)
        self.assertGreater(a,2.)
        self.assertGreater(b,2.)
        self.assertAlmostEqual(c,0.)
        self.assertAlmostEqual(d,0.)

    def test_no_negative_noise(self):
        self.assertIsNone(i.fit((2.9,1.)))

    def test_components(self):
        z=i.components()
        self.assertAlmostEqual(z["low_first"][0],2.)
        self.assertAlmostEqual(z["low_second"][1],2.)
        self.assertLess(z["record"][1],2.)
        self.assertGreater(z["record"][0],2.)
