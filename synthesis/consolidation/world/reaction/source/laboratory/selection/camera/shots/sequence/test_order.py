"""Known permutation limits and trace labels."""
from itertools import permutations
import unittest
import numpy as np
from . import order as o


class Order(unittest.TestCase):
    def test_runs_enumeration(self):
        for m in (4,6):
            patterns = set(permutations([0,1]*(m//2)))
            runs = [1+np.count_nonzero(np.diff(p)) for p in patterns]
            for k in range(2,m+1):
                target = sum(abs(v-1-m//2)>=abs(k-1-m//2) for v in runs)/len(runs)
                self.assertAlmostEqual(o.runs_tail(m,k),target)

    def test_reversal_and_gain(self):
        q = np.array([-.2,.1,.4,.7,.5,.1,.2,.3,.1,-.3])
        t = o.metrics(q[None,:])[0]
        np.testing.assert_allclose(t,o.metrics((4*q[::-1]+3)[None,:])[0],atol=1.e-12)
        self.assertAlmostEqual(o.description(q)["drift"],-o.description(q[::-1])["drift"])

    def test_linear_and_alternating(self):
        x = np.arange(20)
        alt = (-1.)**x+.001*x
        self.assertAlmostEqual(o.description(x)["drift"],1.)
        self.assertEqual(o.description(alt)["runs"],20)
        self.assertLess(o.description(x)["steps"],.05)
        self.assertGreater(o.description(alt)["steps"],3.7)

    def test_displayed_trials(self):
        for n in o.ORDERS:
            for j,trace in enumerate(o.OLD["shots"][n]):
                self.assertEqual(trace["trial"][0],(1,22)[j])
                self.assertEqual(len(trace["p"]),18 if n=="2" else 20)
                self.assertTrue(np.all(np.diff(trace["trial"])==1))

    def test_scan_detects_central_run(self):
        y = np.array([0.,.01,0.,1.,1.,1.,0.,0.,.02,0.])
        self.assertEqual(o.description(y)["mean_window"],[3,5])
