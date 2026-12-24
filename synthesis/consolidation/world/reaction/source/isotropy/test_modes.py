"""One gradient for the force, propagation and radiation in the matched studies."""
import unittest
import numpy as np
from . import modes as m


class Matched(unittest.TestCase):
    def test_original(self):
        for shape in ("sphere","product"):
            for name in ("pair","four"):
                original = m.t.modes(48,16,shape,name,m.c.ALPHA)
                lam,b = m.bank("old",48,16,shape,1)
                for x,y in zip(original,(lam,b["first"],b[name])):
                    np.testing.assert_allclose(x,y,rtol=1.e-11,atol=1.e-11)

    def test_real_gradient(self):
        for model in ("full","mean"):
            for k,v in m.real_check(model,24).items():
                self.assertLess(v,1.e-10,k)

    def test_reciprocity(self):
        for model in ("full","mean","old"):
            lam,b = m.bank(model,32,16,"sphere",1)
            for step in ("clock","half","native"):
                a = m.clock(model,step)
                rows = m.work(lam,b,32,a)
                for pl in ("pair","four","six","eight"):
                    modes = lam,b["first"],b[pl]
                    dt = 1/(32*a)
                    for tag,f in m.pulses(32,a).items():
                        k = m.t.kernel((lam,modes[1]*lam**2,modes[2]*lam**2),dt,2*len(f))
                        pair = m.drive.convolve(f,k[:2]*dt**2)
                        np.testing.assert_allclose(rows[pl][tag],m.drive.line(pair,dt),
                                                   rtol=0.,atol=1.e-10)

    def test_release(self):
        for model in ("old","full","mean"):
            lam,b = m.bank(model,48,16,"sphere",1)
            for normal in ("axis","body"):
                z = m.t.response(m.plane(lam,b,"eight",normal),48,m.clock(model,"native"),
                                 m.t.r.MASSES[0])
                self.assertEqual(z["status"],"ok")
                self.assertLess(max(z["error"].values()),1.e-10)
                if normal=="body":
                    self.assertLess(z["forward"]["change"],1.e-10)
