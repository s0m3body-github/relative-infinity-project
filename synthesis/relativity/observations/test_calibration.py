import unittest
import numpy as np
from . import calibration as c, verify


class Calibration(unittest.TestCase):
    def test_astrometry(self):
        fit, cov, half, operator = c.direct()
        gold=verify.parallax("")
        np.testing.assert_allclose(fit[2:],gold["motion_parallax"],atol=2e-8)
        np.testing.assert_allclose(cov,operator@operator.T,atol=1e-12)
        np.testing.assert_allclose(2*half,cov,atol=1e-12)
        self.assertAlmostEqual(fit[4],1.06,places=2)
        np.testing.assert_array_equal(np.round(np.sqrt(half.diagonal()[2:]),2),[.02,.05,.07])
        self.assertGreater(np.sqrt(cov[4,4]),.10)
        self.assertLess(np.sqrt(cov[4,4]),.11)
        boot,singular=c.resample(4096,1729)
        self.assertEqual(len(boot)+singular,4096)
        self.assertLess(abs(np.median(boot[:,2])-1.07),.03)

    def test_clocks(self):
        ptb=verify.clocks()["empirical"]
        np.testing.assert_allclose(ptb["potential"],[3918.1,2.6],atol=.04)
        self.assertLess(abs(ptb["geodetic_minus_clock_z"]),1)
        p=c.clock_results()
        self.assertLess(abs(p["both"]["z"]),1)
        self.assertGreater(p["gravity"]["z"],1000)
        self.assertLess(p["rotation"]["z"],-1000)
