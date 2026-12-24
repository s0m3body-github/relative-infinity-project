"""Spatially continuous control using momentum rather than bond currents."""
import unittest
import numpy as np


class Fourier(unittest.TestCase):
    def test_potential_and_velocity(self):
        from . import spectral as s
        from .. import pump
        k=.5
        for tag in ("pass20","turn30","backward","sliding"):
            t=np.array([.08,.42,.67,.95])
            n=32
            x=np.arange(n)/n
            states=np.exp(2j*np.pi*x[:,None]*np.arange(-5,6))/np.sqrt(n)
            v=pump.matrices(tag,t,n,k,1).diagonal(axis1=1,axis2=2)-2*(n/np.pi)**2
            want=states.conj().T@(v[:,:,None]*states)
            H,vel=s.matrix(tag,t,k,5)
            np.testing.assert_allclose(H,want+np.diag((2*np.arange(-5,6)+k/np.pi)**2),atol=2e-12)
            h=1e-5
            d=(s.matrix(tag,t,k+h,5)[0]-s.matrix(tag,t,k-h,5)[0])/(2*h)
            np.testing.assert_allclose(d[0],np.diag(vel),atol=3e-9)

    def test_integrated_current(self):
        from . import spectral as s
        for method in ("mid","gauss"):
            r=s.solve("forward",1.,2,4,4,96,method)
            b=s.solve("backward",1.,2,4,4,96,method)
            z=s.solve("fixed",1.,2,4,4,96,method)
            np.testing.assert_allclose(z["position"],0.,atol=2e-9)
            np.testing.assert_allclose(r["position"],-np.array(b["position"]),atol=2e-9)
            self.assertGreater(r["position"][0],.1)
            self.assertLess(r["norm_error"],1e-10)

    def test_method_refinement(self):
        from . import spectral as s
        v=[s.solve("fast",2.,1,5,4,n,m)["fit"] for n,m in
           ((512,"mid"),(256,"gauss"),(512,"gauss"))]
        self.assertAlmostEqual(v[0],v[2],delta=.001)
        self.assertAlmostEqual(v[1],v[2],delta=.001)
