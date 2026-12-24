import unittest
import numpy as np
from scipy.optimize import linprog
from . import shapes as s


class Radial(unittest.TestCase):
    def test_controls(self):
        for mesh in ("low","high"):
            b,rows = s.instruments("main",mesh)
            np.testing.assert_allclose(rows[:25,0],s.OLD["original"]["response"][:25],atol=1.e-6)
            self.assertTrue(max(abs(rows[25:,0]-1.))<5.e-6)
            # Integrated impulses sum to the difference of the two end responses.
            np.testing.assert_allclose((-np.diff(rows)@np.ones(len(b)-1)),
                                       rows[:,0]-rows[:,-1],atol=1.e-10)
            for k in s.PROFILES:
                g = s.shape(k,np.array([[70.,40.],[180.,3.]]),b)
                self.assertLessEqual(np.max(abs(g)),1.00000001)
                self.assertEqual(g[:,-1].tolist(),[0.,0.])

    def test_elimination(self):
        rng = np.random.default_rng(411)
        x = np.array(s.OLD["original"]["response"])
        y = rng.normal(0.,.04,(27,30))
        y[-3:] *= .001
        for fixed in (True,False):
            ii = s.PRIMARY
            lo,hi,a,b,m = s.interval(x,y,ii,fixed)
            for i in range(y.shape[1]):
                z = np.column_stack((x[ii],y[ii,i]))
                target = s.TARGET[ii]
                e = s.HALF[ii]
                q = linprog([0.,0.],A_ub=np.vstack((z,-z)),b_ub=np.r_[target+e,-target+e],
                            bounds=[(1,1) if fixed else tuple(s.FAR),(-.75,.75)],method="highs")
                self.assertEqual(q.success,bool(lo[i]<=hi[i]))
