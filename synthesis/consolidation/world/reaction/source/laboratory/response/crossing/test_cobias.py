import unittest
import numpy as np
from . import cobias as x, guardfield as g, common as c


class Together(unittest.TestCase):
    def test_limit(self):
        a,b,d = x.response(np.full(6,c.p.APEX_DELAY),0.,.24,"fine")
        u,v = g.axis()
        np.testing.assert_allclose(a,c.BASE,atol=2.e-8)
        np.testing.assert_allclose(b,u,rtol=1.e-6,atol=1.e-7)
        np.testing.assert_allclose(d,v,rtol=1.e-6,atol=1.e-6)

    def test_cover(self):
        a,q = g.axis()
        for name in x.GATES:
            monitors = x.monitors(name,"fine")
            model,convert = x.build(c.BASE,a,q,monitors)
            w = np.array([-.31,.45,.17])
            m = convert@w
            field = np.linalg.norm(monitors@m,axis=1)
            self.assertAlmostEqual(float(np.mean(field**2)),float(w@w))
            y = x.j.values(model,w[None])[0]
            shifted = c.BASE+c.SCALE*(a@m+m@q@m).reshape(6,3)
            np.testing.assert_allclose(y[:22],c.pulls(shifted)[c.PRIORITY],atol=1.e-9)
            np.testing.assert_allclose(y[22:],2*field**2,atol=1.e-10)
