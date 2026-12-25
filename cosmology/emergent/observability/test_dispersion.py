import unittest
import numpy as np
from . import dispersion as d


class Integration(unittest.TestCase):
    def test_free(self):
        n=8
        a=d.r.p.launch("AB","off",192,n,.03)
        before=a.z.copy()
        a.h[0].fill(1.)
        a.v[0].fill(.2)
        d.drift(a,d.factors(n,1/n,False))
        for port,direction in enumerate((1,-1)):
            np.testing.assert_allclose(a.z[:,port],np.roll(before[:,port],direction,axis=1),
                                       rtol=0.,atol=2e-14)
        np.testing.assert_allclose(a.h[0],1+.2/n,atol=2e-14)
        np.testing.assert_allclose(a.v[0],.2,atol=2e-14)

    def test_reverse(self):
        for lattice in (True,False):
            a=d.r.p.launch("AB","off",192,8,.03)
            before=d.r.copy(a)
            d.advance(a,8,0,6,1/16,lattice)
            np.testing.assert_allclose(np.sum(abs(a.z)**2,axis=(1,2)),
                np.sum(abs(before.z)**2,axis=(1,2)),atol=1.e-11,rtol=0.)
            d.advance(a,8,6,6,-1/16,lattice)
            self.assertLess(d.r.error(a,before),1.e-11)

    def test_budget(self):
        for method in ("wave","grid"):
            row=d.run(method+"_300_8_2",end=1)
            self.assertLess(row["loss"],1.e-10)
            self.assertEqual(row["last"],1.)
            self.assertIsNone(row["first"]["old"])
            self.assertLess(row["peak"]["native"],1.e-4)
