import unittest
import numpy as np
from . import portal_readout as p


class Readout(unittest.TestCase):
    def test_constant_and_delay(self):
        f=np.linspace(1000.,1700.,32)
        d=1e6/f**2
        y=-3+8*(d-d.mean())
        z=p.score(f,y,np.ones(32))
        self.assertAlmostEqual(z["coefficient_us"][1],8)
        self.assertLess(z["holdout"][1],z["holdout"][0])
        np.testing.assert_allclose(z["signed_us"],y)

    def test_common_recording(self):
        self.assertAlmostEqual(p.error(3.,4.,.5),np.sqrt(13))
        with self.assertRaises(ValueError):
            p.reduce([])
