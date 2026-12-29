import unittest

import numpy as np
from .prediction import fit, motion, permute, contrast, level_area, uncertainty
from .trace import persistent


class PredictionChecks(unittest.TestCase):
    def test_persistence_in_levels(self):
        # Reconstruct the levels rather than using the sliding-increment formula.
        rng = np.random.default_rng(413)
        levels = rng.integers(-7,8,(240,31))
        d = np.diff(levels,axis=1)
        full,short = persistent(d,5)
        for a,b,y in zip(full,short,levels):
            jumps = [j for j in range(2,29) if abs(y[j-1]-y[j-2])<5<=abs(y[j]-y[j-1])]
            ok = [j for j in jumps if all((y[k]-y[j-1])/(y[j]-y[j-1])>=.5
                                          for k in (j+1,j+2))]
            self.assertEqual((a,b),(len(jumps),len(ok)))

    def test_time_reversal(self):
        x = np.array([[0,5,-4,0,0,np.nan],[0,2,4,0,-1,1.]])
        back = permute(x,"back")
        np.testing.assert_array_equal(permute(back,"back"),x)
        np.testing.assert_allclose(level_area(x),level_area(back))
        for a,b in zip(x,back):
            aa,bb = (t[np.isfinite(t)] for t in (a,b))
            np.testing.assert_array_equal(np.correlate(aa,aa,"full"),np.correlate(bb,bb,"full"))
        np.testing.assert_array_equal(np.sort(abs(x)), np.sort(abs(permute(x,"shuffle"))))

    def test_held_out_outcomes_do_not_enter_fit(self):
        X = np.array([[0.,2.],[1,2],[2,2],[3,12],[4,7]])
        y = np.array([0,2,4,6,8.])
        train = np.array([1,1,1,0,0],bool)
        pred,coef = fit(X,y,train,~train)
        self.assertGreater(coef[0],0)
        self.assertEqual(coef[1],0)
        y[~train] = 100
        np.testing.assert_array_equal(fit(X,y,train,~train)[0],pred)

    def test_threshold_uses_training_steps_only(self):
        x = np.array([[1.,-2,3,4,np.nan],[2,-1,4,3,5]])
        a = motion(x,[0])
        x[1] *= 10000
        self.assertEqual(motion(x,[0])[2],a[2])
        self.assertEqual(a[2],3.25)

    def test_paired_units(self):
        pairs = np.array([[0,2],[1,3]])
        np.testing.assert_array_equal(contrast(np.array([2.,3.,1.,3.]),pairs),[-1.,0.])
        lo,hi = uncertainty(np.full(40,.25))
        self.assertEqual([lo,hi],[.25,.25])
