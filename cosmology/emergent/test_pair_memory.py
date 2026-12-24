"""Independent time profile and amplitude tests."""
import numpy as np
import unittest
from . import pair_memory as p


class PairMemory(unittest.TestCase):
    def test_equal_derivative(self):
        for shape in p.SHAPES:
            f = p.drive(shape,65536)
            self.assertAlmostEqual(np.sum(np.diff(f)**2)*65536,p.J,delta=2.e-6)
            self.assertAlmostEqual(f[0],0.)
            self.assertAlmostEqual(f[-1],0.)
            if shape!="hump":
                self.assertAlmostEqual(float(np.mean(f)),0.,places=10)

    def test_real_log_second_coefficient(self):
        # A constant offset has the same fractional rate on both bare clocks.
        w = .7
        u = .6+.1j
        z = np.full((2,32),u)
        y = np.zeros_like(z)
        out = np.empty_like(z)
        p.rhs(z[0],y,w,.3,p.v.weights(8),out,0.)
        np.testing.assert_allclose(out[1],.15*out[0],rtol=0.,atol=2.e-14)

    def test_second_variation(self):
        f = p.drive("wave",2*32*8)
        x = p.evolve(.85,f,32,96,8,1,.5,0.,0)
        a = p.evolve(.85,f,32,96,8,1,.5,.001,0)
        b = p.evolve(.85,f,32,96,8,1,.5,.0005,0)
        # Both signed averages are in actual phase units. Restore equal
        # amplitude before removing the leading fourth-order correction.
        self.assertAlmostEqual((16*b[0][0]-a[0][0])/3,x[0][0],delta=1.e-11)
        self.assertLess(abs(4*b[0][0]-a[0][0]),1.e-9)

    def test_clock_pair(self):
        self.assertLess(abs(p.m.K(p.m.MATCH)-p.m.K(.60)),2.e-11)
        self.assertGreater(p.m.K(.85)-p.m.K(.60),.47)
