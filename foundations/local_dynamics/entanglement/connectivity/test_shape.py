"""Check the profile against the discrete endpoint implementation."""
import unittest
import numpy as np


class Shape(unittest.TestCase):
    def test_shape_and_noise(self):
        from .shape import lever, profile, POWERS
        from .link import chain
        n = np.arange(2,16)
        for p in (1.,1.5,2.,2.5,4.):
            pred = n-lever(n,np.array([p]))[0]
            np.testing.assert_allclose(pred,[chain(int(j),True,0,p) for j in n],
                                       rtol=0,atol=2e-13)
        for p in (1.7,2.,2.3):
            y = .96 * lever(n,np.array([p]))
            cost, gain = profile(y,lever(n,POWERS),np.eye(len(n)))
            i = np.argmin(cost[0])
            self.assertAlmostEqual(POWERS[i],p)
            self.assertAlmostEqual(gain[0,i],.96)
