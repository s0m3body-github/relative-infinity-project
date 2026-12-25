"""Analytical predictions to check before accepting a blind score."""
import math
import unittest

from . import inference


class Reconstruction(unittest.TestCase):
    def test_inverse_and_remix(self):
        for h in (-.4, .4):
            p, J, lam = .8, .35, .29
            slope = 2j*lam*J*p*(p+1j*h)
            # A common quadratic drift should cancel.
            z = [slope*t+(1-2j)*t*t for t in (1/1024, 1/512)]
            rec = inference.identify(dict(J=J, Z=[[a.real, a.imag] for a in z]))
            for k, expected in (("p", p), ("lam", lam)):
                self.assertAlmostEqual(rec[k], expected)
                lo, hi = rec[k+"_bounds"]
                self.assertLess(lo, expected)
                self.assertGreater(hi, expected)
            self.assertAlmostEqual(rec["h"], h)
            for original, new in zip((p, h), inference.arms(p, h)[1]):
                self.assertAlmostEqual(new, .5+h if original == p else .5-p)

    def test_refuse_dark_and_uncertain_branch(self):
        for v in (0., 1e-9, .0001):
            self.assertTrue(inference.identify(dict(J=.3, Z=[[0, v], [0, 2*v]]))["abstain"])

    def test_only_sensor_payload(self):
        with self.assertRaises(ValueError):
            inference.identify(dict(J=.3, Z=[[0., 0.]]*2, p=.4))

    def test_mixing_preserves_power(self):
        for p, h in inference.arms(.25, -math.sqrt(3)/4):
            c = p+1j*h
            self.assertAlmostEqual(abs(c)**2, p)
            self.assertAlmostEqual(abs(c)**2+abs(1-c)**2, 1.)
