"""Test reconstruction from independent sectors before refining local contacts."""
import unittest
import numpy as np


class Sectors(unittest.TestCase):
    def test_interlace_and_check_coherent_occupations(self):
        from . import resolved as r
        from .. import exchange
        for tag in ("forward","turn30"):
            for name in r.SETTINGS:
                n,limit,rule=r.SETTINGS[name]
                expected=exchange.solve(tag,.5,2,n,6,limit,rule,"intact")
                k=r.grid.nodes(6)
                a,b=[r.integrate(tag,.5,2,name,x) for x in (k[::2],k[1::2])]
                np.testing.assert_allclose((a["position"].mean(0)+b["position"].mean(0))/2,
                                           expected["position"],atol=1.e-9)
                self.assertLess(a["norm_error"],1e-10)
                self.assertTrue(np.all(a["excited"]>=-1.e-10))
