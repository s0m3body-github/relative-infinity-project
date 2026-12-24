import unittest
import numpy as np
from . import link as l, j1537 as j


class Closure(unittest.TestCase):
    def test_map(self):
        # Compression to proper motions and parallax must preserve the full
        # 26-coordinate increase in chi-square with both sky offsets profiled out.
        for noise in ("quoted","nearby","annual"):
            a,b,_,_,_=l.sky(noise)
            for u in (np.zeros(3),np.array([.5,-1.,2.])):
                _,_,_,_,delta=l.sky(noise,a+b@u)
                self.assertAlmostEqual(delta,float(u@u),places=7)

    def test_shared_state(self):
        ctx=l.setup("quoted","PJM17_best","plane","reference")
        r=l.predict(ctx,np.zeros(8))
        self.assertAlmostEqual(r["shape"],.9772,places=10)
        self.assertAlmostEqual(r["gamma"],2063.76,delta=.1)
        self.assertAlmostEqual(r["gamma"],r["motion"]+r["potential"],places=9)
        self.assertLess(r["motion"],r["potential"])
        self.assertLess(r["field"],0.)
        self.assertGreater(r["shk"],0.)
        self.assertAlmostEqual(r["decay"],r["intrinsic"]+r["field"]+r["shk"],places=9)
        np.testing.assert_allclose(r["sky"],[1.5064187,-25.305749,1.06090029],atol=2.e-6)
        c=l.reference(ctx)
        z=l.solve(ctx,"both",0.,c)
        self.assertLess(z["cost"],1.e-12)
        with self.assertRaises(ValueError):l.reduce([])
