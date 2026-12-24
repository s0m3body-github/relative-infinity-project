import unittest

import numpy as np


class Revisit(unittest.TestCase):
    def test_limit(self):
        from . import revisit as h
        x = np.array([-.31,.4,2.,4.])
        w = np.array([1.2,.01,3.8,12.])
        phase = np.exp(1j*x)
        r = np.array([[.78],[.91]])
        y = phase[:,None]*np.exp(1j*w[:,None]*np.linspace(-.5,.5,32768,endpoint=False)+
                                 1j*w[:,None]/65536)
        beta,eta = h.moments(phase,w,r)
        den = 1-r[:,:,None]*y**2
        np.testing.assert_allclose(beta,np.mean(2/den-1,axis=-1),atol=2.e-7)
        np.testing.assert_allclose(eta,np.mean(y/den,axis=-1),atol=2.e-7)

    def test_authorized_transfer(self):
        from . import revisit as h
        for atom in h.ATOMS:
            old = h.detector(atom)
            self.assertLess(old["error"],1e-9)
            for path in (12,13):
                x = h.packet(h.GRID.index((atom,5,path,"first")), (1,8,64,0))
                self.assertLess(x["flux"],1.e-7)
                self.assertLess(x["control"],1.e-9)
                self.assertGreater(abs(np.array(x["values"][0])-x["values"][-1]).max(),1.e-10)
        with self.assertRaises(ValueError):
            h.reduce([])
