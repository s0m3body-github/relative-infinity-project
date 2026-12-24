"""Check the readout-space calibration against known common input spectra."""
import unittest
import numpy as np
from . import amplitude as a,exchange as e


class Amplitude(unittest.TestCase):
    def test_idle_control(self):
        n,y,u = e.measurements("woL",1.)
        z = e.basis("mixed",5)
        for spread in ("gaussian","broad","narrow"):
            for mode in ("raw","component","length"):
                pars = a.infer(n,z,"single",mode,y[None],u,u,spread)
                self.assertTrue(np.all(pars>=0))
                signal = e.model(n,z,"single","idle",np.array([0.]),pars,spread)[0,0]
                self.assertTrue(np.all((signal>=0)&(signal<=1)))
                if spread=="gaussian":
                    init = e.infer(n,z,"single",mode,y[None],u,u)
                    old = e.model(n,z,"single","idle",np.array([0.]),init)[0,0]
                    err = lambda x:np.linalg.norm((e.display(x,u,mode)-y)/u)
                    self.assertLessEqual(err(signal),err(old)+1.e-6)

    def test_static_rephasing(self):
        n = np.arange(1,31)
        z = np.array([1.+0j])
        p = np.array([[.2,.3,.04]])
        for spread in ("gaussian","broad","narrow"):
            v = e.model(n,z,"single","idle",np.array([0.]),p,spread)[0,0]
            np.testing.assert_allclose(v[0],np.exp(-.2))
            if spread=="broad":
                np.testing.assert_allclose(v[1],np.exp(-.3)/(1.+.02*n*n))

    def test_injected(self):
        n,_,u = e.measurements("woL",1.)
        z = np.array([0j,1.+0j,.998+0j])
        p = np.array([[.08,.14,.00008,.000001,.00000003]])
        for spread in ("gaussian","broad","narrow"):
            x = np.array([0.])
            y = e.model(n,z,"single","idle",x,p,spread)[:,0]
            m = a.infer(n,z,"single","raw",y,u,u,spread)
            pred = e.model(n,z,"single","idle",x,m,spread)[:,0]
            np.testing.assert_allclose(pred,y,atol=.002,rtol=0.)
