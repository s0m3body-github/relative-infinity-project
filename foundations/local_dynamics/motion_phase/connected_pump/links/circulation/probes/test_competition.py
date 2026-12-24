"""Lock the signed alternatives before examining the held-out drives."""
import unittest
import numpy as np


class Competition(unittest.TestCase):
    def test_idle_overlap_and_common_dilation(self):
        from .competition import response
        p,q = -.03,.18
        for rule in ("shared","own","cross"):
            np.testing.assert_allclose(response(p,q,1.,.04,rule,0.), [p,q])
            np.testing.assert_allclose(response(p,q,0.,.04,rule,1.), [p,q])
        for frac in (.5,1.):
            a,b = response(p,q,1.,.04,"shared",frac)
            self.assertAlmostEqual((a/p)/(b/q),1.)
            for label,sign in (("own",1),("cross",-1)):
                a,b = response(p,q,1.,.04,label,frac)
                self.assertGreater(sign*np.log((a/p)/(b/q)),0.)

    def test_unknown_high_joint_data_cannot_train(self):
        from . import competition as c
        raw, sigma, W, V, y, cov = c.inputs()
        fit = c.fit(raw@W.T, raw@V.T, y, cov)
        other = y.copy()
        other[-3:] += 1.
        np.testing.assert_allclose(fit,c.fit(raw@W.T, raw@V.T, other, cov))
        self.assertAlmostEqual((raw@W.T+raw@V.T)[-1],.152014,delta=2.e-6)
