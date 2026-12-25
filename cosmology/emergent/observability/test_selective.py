"""The receiver orientation and its mechanical reaction must change together."""
import unittest
import numpy as np
from . import bridge, local, selective_fd


class Transducer(unittest.TestCase):
    def test_expectation(self):
        for j in range(32):
            a = bridge.coeff(j)
            np.testing.assert_allclose(local.rotate_y(local.rotate_y(a)),a)
            self.assertAlmostEqual(np.vdot(a,local.rotate_y(a)),2*a[1].imag)

    def test_short_box_failure(self):
        # Original box, original input, four cells removed on each side.
        x = np.arange(-8*64,8*64)/64
        y = local.prepare(x,"plus")
        y[2][:] = .25
        args = (.5,1.,1.5,1.,1/3)
        f = local.Fourier(x.size,64,selective=True).rhs(y,*args)[0]
        g = selective_fd.rhs(y,64,*args)[0]
        self.assertAlmostEqual(np.max(abs((f-g)[:,4:-4])),.01510833,delta=1e-8)

    def test_reaction(self):
        n = 64
        x = np.arange(-32*n,32*n)/n
        ops = local.Fourier(x.size,n,selective=True)
        args = (.5,1.,1.5,1.,1/3)
        for label,sign in (("plus",1),("minus",-1)):
            y = local.prepare(x,label)
            y[2][:] = .25
            plain = local.Fourier(x.size,n)
            rhs = ops.rhs(y,*args)
            control = plain.rhs(y,sign*args[0],*args[1:])
            for r,c,d in zip(rhs,control,selective_fd.rhs(y,n,*args)):
                np.testing.assert_allclose(r,c,atol=1e-12)
                np.testing.assert_allclose(r[...,4:-4],d[...,4:-4],atol=2e-8)
            self.assertAlmostEqual(local.totals(y,ops,*args)["H"],
                                   local.totals(y,plain,sign*args[0],*args[1:])["H"])
