import unittest
import numpy as np
from . import fountain as f


class Fountain(unittest.TestCase):
    def test_gaussian(self):
        v = np.linspace(-2.,2.,4097)
        w = np.exp(-.5*(v/.2)**2)
        r = f.envelope(v,w.astype(complex),30,65536)
        self.assertAlmostEqual(r["peak"],1.,places=7)
        expected = 1.e9/(30*f.p.K/2*.2)
        self.assertLess(abs(r["width"]/expected-1.),.001)

    def test_order(self):
        v = np.array([-.002,0,.001])
        cloud = (v,np.zeros((3,2)),np.zeros((3,2)))
        q = f.sequence(cloud,0.,.001,64,True)
        _,g = f.op.propagate(v,np.full(3,np.pi),60,64)
        _,h = f.op.propagate(v,np.full(3,np.pi/2),30,64)
        for n in f.ORDERS:
            signal,total,phase,dose = q[n]
            transmission = abs(g)**(2*(n-2))
            np.testing.assert_allclose(total/q[2][1],transmission,atol=2.e-10)
            np.testing.assert_allclose(abs(signal)/total,4*abs(h)**2*(1-abs(h)**2),atol=1.e-10)
            np.testing.assert_allclose(dose,n-2,atol=1.e-10)
            np.testing.assert_allclose(phase,0.,atol=1.e-10)

    def test_linear_wavefront(self):
        for j in (1,7,44):
            t = f.times(j,.001)
            self.assertAlmostEqual(np.array([1,-1,-1,1])@t,0.)
            self.assertTrue(0<t[0]<t[1]<t[2]<t[3]<2*f.T)
