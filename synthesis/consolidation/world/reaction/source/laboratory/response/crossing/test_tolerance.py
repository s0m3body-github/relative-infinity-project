"""Preserve label-only inference, changes to apex time and the reserved uppermost height."""
import unittest
import numpy as np
from . import tolerance as q, launch as l, common as c


class Tolerance(unittest.TestCase):
    def test_exact(self):
        for kind in q.MODES:
            u,t0 = q.params(kind)
            y = .2+l.rise(q.X,1.319,l.lattice(kind))
            np.testing.assert_allclose(q.interval(u,y-t0,.0001),
                 [1.319-.0002/np.ptp(u),1.319+.0002/np.ptp(u)],atol=2.e-12)
            self.assertLess(float(q.cost(np.array([1.319]),kind,y)[0]),1.e-12)
            self.assertLess(float(q.cost(np.array([1.319]),kind,y+9.)[0]),1.e-12)

    def test_time_shift(self):
        for brake,d in ((0.,0.),(.001,.00075),(.002,.0005)):
            for kind in q.MODES:
                t = np.array([1.306,1.336,1.363])
                high,delays,span = q.paths(t,kind,brake,d,"fine")
                for i in range(len(t)):
                    v,w = l.paths(delays[i],d,l.distance("flight",brake,0.),96)
                    self.assertAlmostEqual(span,w)
                    np.testing.assert_allclose(v,high[i],atol=2.e-8,rtol=0.)

    def test_reserved(self):
        y = np.stack([c.BASE.copy(),c.BASE.copy()])
        y[1,-1,1] += .2
        scores = q.metrics(y)
        self.assertAlmostEqual(scores["other"][0],scores["other"][1])
        self.assertGreater(scores["primary"][1],scores["primary"][0])
        self.assertEqual(len(q.X),6)
