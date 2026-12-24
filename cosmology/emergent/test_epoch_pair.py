"""A matched physical launch and a check of the conformal to proper time change."""
import numpy as np
import unittest
from . import epoch_pair as p


class Epoch(unittest.TestCase):
    def test_scale(self):
        for a in (1,2,4,8):
            f = p.scale(a,0.)
            self.assertAlmostEqual(f[0],1.)
            self.assertAlmostEqual(f[1],0.)
            self.assertAlmostEqual(f[2]*384**2,1/a**4)
            self.assertAlmostEqual((p.scale(a,.002)[0]-p.scale(a,-.002)[0])/.004,p.rate(a),9)

    def test_launch(self):
        for a in (1,2,4,8):
            v = p.peculiar(a,"total",.015)
            self.assertAlmostEqual(2*v+20*p.rate(a),.030)

    def test_scale_equation(self):
        a = 4
        s = 7.
        b = lambda x:np.log(p.scale(a,x)[0])
        self.assertAlmostEqual((b(s+.2)+b(s-.2)-2*b(s))/.04,
                               np.exp(-2*b(s))/(384**2*a**4),delta=1.e-12)

    def test_zero_force(self):
        t = np.linspace(0,200,30)
        for a in (1,2,4,8):
            R = p.model(a,0.,0.,t)
            np.testing.assert_allclose(R,20*np.hypot(1.,np.sqrt(a*a-1)+t/384)/a,rtol=1.e-8)
