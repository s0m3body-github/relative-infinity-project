"""Direct volume, static contact and cold-start comparisons."""
import unittest
import numpy as np
from . import fixed as f
from ..rotation.flux.isolated import pulse as p


class Fixed(unittest.TestCase):
    def test_native(self):
        for model in ("old","full","mean"):
            n,w,shape,pl = 64,16,"sphere","eight"
            a = f.m.clock(model,"native")
            z = f.grid(model,n,w,shape,n,a)
            h = np.array([1.,0.])
            y = f.project(z,pl,h)
            mass = f.t.r.MASSES[0]
            paths = f.solve(n,a,mass,y,y["B"],y["D"],y["D"])
            lam,b = f.m.bank(model,n,w,shape,1)
            ref = f.t.response((lam,b["first"],b[pl]),n,a,mass,paths=True)
            np.testing.assert_allclose(paths[0],ref["q"],atol=1.e-10,rtol=0.)
            np.testing.assert_allclose(paths[1],ref["velocity"]/f.t.OMEGA,atol=1.e-10,rtol=0.)

    def test_images(self):
        # The independently propagated old pulse has exactly finite support.
        n,w,step = 64,16,"clock"
        a = f.m.clock("old",step)
        r = p.radius(n,w)
        waves = p.transform(p.propagator(n,step,0,r),r)
        N = f.enlarge("old",n,w,a)[0]
        self.assertLess(f.enlarge("old",n,w,a)[1],1.e-26)
        y = f.grid("old",n,w,"sphere",N,a)
        for pl in ("pair","four"):
            actual = f.project(y,pl,np.array([1.,0.]))["P"]
            target = p.kernels(p.weights(n,w,"sphere",pl,"axis"),step,n,waves)[0]
            self.assertLess(float(np.max(abs(actual-target)))/f.q.SCALE[1],1.e-10)

    def test_step(self):
        for model in ("full","mean"):
            a = f.m.clock(model,"native")
            z = f.grid(model,32,16,"sphere",32,a)
            y = f.project(z,"eight",np.array([1.,0.]))
            with self.assertRaises(ArithmeticError):
                f.solve(32,a,f.t.r.MASSES[0],y,y["B"],y["D"],y["D"])
