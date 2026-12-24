"""Static coefficients from a local Green function, independent of the radiation history."""
import unittest
import numpy as np
from . import green as g
from .. import response as s
from ... import local as l


class Green(unittest.TestCase):
    def test_inverse(self):
        for side in (0,32):
            a,b = g.infinite(10,80) if not side else g.periodic(10,side)
            self.assertLess(max(g.identity(a,b,side)),1.e-10)
            self.assertAlmostEqual(b[0,0,0],0.,places=12)
            self.assertLess(b[1,0,0],0.)
            np.testing.assert_allclose(a,a.transpose(2,0,1),rtol=0,atol=1.e-12)

    def test_full_field(self):
        for shape,placement,normal in (("product","pair","axis"),("sphere","four","skew")):
            n,w = 32,16
            source = g.Source(n,w,shape,placement,normal)
            field = source.read(g.periodic(source.radius,n),1)
            bank = s.bank(n,w,shape,placement,normal)
            _,zero,_ = s.kernels(bank,n,"clock")
            for key in ("C0","C1"):
                np.testing.assert_allclose(field[key],bank[key],atol=1.e-5,rtol=1.e-10)
            np.testing.assert_allclose(field["H"],zero[0],rtol=1.e-9,atol=1.e-5)
            np.testing.assert_allclose(field["adjusted"],zero[0]+zero[3],rtol=1.e-9,atol=1.e-5)
            np.testing.assert_allclose(field["B"],[u.sum() for u in bank["modes"][1:]],
                                       rtol=1.e-10,atol=1.e-7)
            np.testing.assert_allclose(field["D"],[u@bank["modes"][0] for u in bank["modes"][1:]],
                                       rtol=1.e-10,atol=1.e-5)

    def test_volume_and_quadrature(self):
        source = g.Source(64,16,"sphere","four","axis")
        a,b = [source.read(g.infinite(source.radius,m),0) for m in (88,136)]
        self.assertLess(g.gap(a,b),1.e-10)
        unit,big = [source.read(g.periodic(source.radius,64*side),side) for side in (1,2)]
        self.assertGreater(g.gap(unit,big),1.e-10)
        self.assertLess(g.gap(big,a),g.gap(unit,a))
        self.assertLess(l.peak(a["C1"]-a["C1"].T),1.e-6)
