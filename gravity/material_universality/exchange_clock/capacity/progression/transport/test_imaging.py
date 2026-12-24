import unittest

import numpy as np


class Imaging(unittest.TestCase):
    def test_summed_spins_use_same_denominator(self):
        from . import imaging as a
        raw = a.m.response(np.array([.714,1.1]),.015,.1,"long")
        p,weights = a.observe(raw,.149,.04)
        self.assertTrue(np.all(weights["1D"]<1))
        for x,y in (("3a","3d"),("3c","3f"),("3b","3e")):
            np.testing.assert_allclose(p[x]+p[y],p["1D"],atol=2.e-12)
            np.testing.assert_allclose(weights[x],weights["1D"])
        ideal,f = a.observe(raw,0.,0.)
        np.testing.assert_allclose(ideal["4B"],raw["4B"])
        np.testing.assert_allclose(f["4B"],1.,atol=1.e-12)
        with self.assertRaises(ValueError):
            a.reduce([])

    def test_conditioned_slack(self):
        from . import imaging as a
        for sign in (-1,1):
            for prob in (.4,1.):
                x = np.array([[sign*1.9,sign*2.2]])*prob
                data = a.constraints(x,prob*np.ones_like(x))
                np.testing.assert_array_equal(abs(data).max(axis=0)<=2,[True,False])
        self.assertEqual(len(a.GRID),325)
