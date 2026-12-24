import unittest
import numpy as np
from . import channels as c


class Channels(unittest.TestCase):
    def test_alignment(self):
        # A late channel must be advanced. A 90 degree PA change reverses Q and U.
        x=np.zeros((2,32))
        x[0,6]=x[1,9]=1
        a=c.rotation(x,np.array([0.,3.]))
        np.testing.assert_allclose(a[0],a[1],atol=1.e-12)
        w=np.array([1.,2.])
        f=np.array([1250.,1450.])
        p=(3+4j)*np.exp(2j*152.3*(299.792458/f)**2)
        y=np.stack([a,p.real[:,None]*a,p.imag[:,None]*a])
        i,l=c.combine(f,w,y,152.3)
        np.testing.assert_allclose(l,(3+4j)*i,atol=1.e-12)

    def test_metadata(self):
        for k in (0,9,16):
            i,_,_,_=c.read(k)
            self.assertTrue(217<i["dm"]<218)
            self.assertTrue(.143<i["nbin"]*i["dt"]<.145)
            self.assertGreater(i["centre"],1000)
