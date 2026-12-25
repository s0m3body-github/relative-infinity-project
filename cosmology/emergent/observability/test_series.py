import unittest
import numpy as np
from . import series as s


class Series(unittest.TestCase):
    def test_constant_background(self):
        for lam in (0.,.2,1/3):
            y = s.rate(.85,2.,0.,lam)
            self.assertAlmostEqual(float(y[0]),1.,13)
            self.assertLess(float(max(abs(y[1:]))),1.e-12)

    def test_time_symmetry(self):
        y = s.rate(.85,2.,.04,1/3)
        self.assertLess(float(max(abs(y[1::2]))),1.e-12)
        np.testing.assert_allclose(s.rate(.85,2.,-.04,1/3),y,atol=1.e-12,rtol=0.)

    def test_known_bad_window(self):
        p = s.read()["primary"]
        self.assertFalse(p["rate_onset"]["pass"])
        self.assertTrue(p["onset"]["pass"])
        self.assertEqual(p["X"]["first_certain"],18)
        self.assertEqual(p["y"]["final"],0)
        self.assertEqual(s.read()["thin"]["y"]["final"],1)

    def test_blind_coefficient(self):
        y = s.rate(.85,2.,.04,1/3)-s.rate(.85,2.,.04,0.)
        np.testing.assert_allclose(y[:4],0,atol=1e-12)
        self.assertAlmostEqual(float(y[4]),s.read()["primary"]["rate_onset"]["C"],14)
