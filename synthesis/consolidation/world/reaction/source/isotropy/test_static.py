"""One compact force polynomial, two Green kernels and the original source."""
import unittest
import numpy as np
from . import static as q
from ..rotation.flux.isolated import green as g


class Static(unittest.TestCase):
    def test_infinite(self):
        for x,y in zip(q.infinite("old",14,72),g.infinite(14,72)):
            np.testing.assert_allclose(x,y,rtol=0.,atol=1.e-12)

    def test_operator(self):
        for model in ("old","full","mean"):
            kernels = q.infinite(model,16,76)
            self.assertLess(max(q.identity(model,kernels)),1.e-10)

    def test_compact(self):
        for model in ("old","full","mean"):
            for shape in ("sphere","product"):
                a = q.compact(model,48,16,shape,34)
                b = q.periodic(model,34,48)
                c = q.static(a,b,48)
                direct = q.direct(model,48,16,shape,48)
                self.assertLess(q.error(c,direct),1.e-10)

    def test_contact(self):
        n = 64
        r = 32
        a = q.compact("old",n,16,"sphere",r)
        c = q.static(a,q.infinite("old",r,120),n)
        for k in ("pair","four"):
            z = g.Source(n,16,"sphere",k,"axis")
            f = z.read(g.infinite(z.radius,120),0)
            for i,tag in enumerate(("B","D")):
                for j,u in enumerate(("first",k)):
                    self.assertLess(abs(c[u][i]-f[tag][j])/q.SCALE[i],1.e-10)
