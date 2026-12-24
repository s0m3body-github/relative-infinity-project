import unittest
import numpy as np
from . import coupled as x, common as c, cloud


class Coupled(unittest.TestCase):
    def test_scattering(self):
        v = np.linspace(-.005,.005,11)
        for width,area in [(30,np.pi/2),(60,np.pi),(200,np.pi)]:
            q = x.propagate(v,np.full_like(v,area),width,96)
            np.testing.assert_allclose(q,x.pulse.pulse(v,area,width,96),atol=2.e-12)
            np.testing.assert_allclose(abs(q[0])**2+abs(q[1])**2,1.,atol=1.e-12)

    def test_repeated(self):
        v = np.zeros((11,3))
        v[:,2] = np.linspace(-.003,.003,11)
        w0,w1 = x.beam(v*0,v,.001,96,"plane",0.)
        h = x.pulse.pulse(v[:,2],np.pi/2,30,96)
        m = x.pulse.pulse(v[:,2],np.pi,60,96)
        for n in (4,52):
            old = x.pulse.fringe(n,h,m,h).T
            np.testing.assert_allclose(w0[n],old,atol=2.e-11)
        np.testing.assert_allclose(w1["brake"],abs(m[1])**54,atol=1.e-12)

    def test_cancellation(self):
        y = np.array([-.018,.03,-.001])[None,None,None,:]
        phase = np.ones((8,2,6,3))*y
        phase[:,1] = 0.
        w = np.ones((8,2,3),complex)
        a = x.read(np.exp(1j*phase),w,w)
        np.testing.assert_allclose(a[0],cloud.detect(phase,w[:,:,0]),atol=1.e-12)
        z = w.copy()
        z[:,0] *= np.exp(.008j)
        b = x.read(np.exp(1j*phase),w,z)
        np.testing.assert_allclose((a[0]-b[0])[0],.008*c.SCALE,atol=1.e-12)

    def test_paths(self):
        result,_,_ = x.gravity("copy","axis","cold",1,(4,12,52,1,64))
        np.testing.assert_allclose(cloud.detect(result,np.ones((1,2))),c.BASE,atol=1.e-7)
