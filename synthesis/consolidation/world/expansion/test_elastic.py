"""Two independent mechanical solutions and a freely dilating control."""
import unittest
import numpy as np
from . import elastic as e


class Elastic(unittest.TestCase):
    def test_single_layer(self):
        s,k,g = map(np.array,([0.,1.],[2.5],[.4]))
        value,y = e.minimum(s,k,g)
        self.assertEqual(value,2.5)
        self.assertEqual(y.tolist(),[1.])

    def test_uniform(self):
        for shear in (0.,.5,2.):
            s = np.array([0.,.002,.08,.2,.77,1.])
            k = np.full(5,2.)
            g = np.full(5,shear)
            self.assertAlmostEqual(e.recursion(s,k,g),2.)
            result,disp = e.minimum(s,k,g)
            np.testing.assert_allclose(disp,1.,atol=1.e-12,rtol=0.)
            self.assertAlmostEqual(result,2.)
            self.assertAlmostEqual(e.work(s,k,g,disp,free=1.),0.,places=12)

    def test_two_layers(self):
        s,k,g = map(np.array,([0.,.3,1.],[2.,1.],[2.,.75]))
        self.assertAlmostEqual(e.recursion(s,k,g),1.+.6/2.7)
        self.assertAlmostEqual(e.minimum(s,k,g)[0],1.+.6/2.7)
        self.assertAlmostEqual(e.recursion(s,k,g*0),1./.85)
        self.assertAlmostEqual(e.work(s,k,g,np.ones(2)),1.3)

    def test_profile(self):
        for source in ("speeds","moduli"):
            z = e.trial(source,4)
            self.assertLess(z["error"],1e-8)
            self.assertLess(abs(z["mass_ratio"]-1),.01)
            self.assertGreater(z["b"]["radial"],0.)
            self.assertLess(z["b"]["radial"],1.e-7)
            self.assertGreater(z["b"]["uniform"],z["b"]["radial"])
