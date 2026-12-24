"""Source sign, zero mode, reflection and rotation-step controls."""
import unittest
import numpy as np
from . import zero_mean as z


class ZeroMean(unittest.TestCase):
    def test_rest_sign(self):
        for speed in ("old","one"):
            samples = [z.observation("AB","B",48,n,speed) for n in (24,48,96)]
            r = samples[-1]
            self.assertLess(r["observed"],0.)
            # The velocity increment averages force over a step. Keep the original
            # absolute criterion on the zero-step estimate, and check refinement.
            errors = [abs(v["predicted"]-v["observed"]) for v in samples]
            self.assertLess(errors[2],.4*errors[1])
            self.assertLess(errors[1],.4*errors[0])
            limit = (4*r["observed"]-samples[1]["observed"])/3
            self.assertAlmostEqual(r["predicted"],limit,delta=1.e-13)
            self.assertAlmostEqual(r["predicted"],r["line_limit"],delta=1.e-13)

    def test_source_free(self):
        self.assertEqual(z.observation("AC","A",48,24,"one")["observed"],0.)

    def test_distant(self):
        x,y = [z.observation(i,"B",48,24,"one") for i in ("centre","far")]
        self.assertAlmostEqual(x["predicted"],y["predicted"],delta=1.e-16)
        self.assertLess(x["core"],y["core"])

    def test_return(self):
        for speed in ("old","one"):
            u,h,p,g,w,c = z.prepare("AC","D",48,24,speed)
            state = (u,h,p)
            initial = [a.copy() for a in state]
            for count in (23,-23):
                z.update(u,h,p,24,g,w,c,count)
            for x,y in zip(initial,state):
                np.testing.assert_allclose(x,y,atol=5.e-13,rtol=0)
