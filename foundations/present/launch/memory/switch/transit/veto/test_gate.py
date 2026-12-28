"""Controls for the registers, shared budget and alternatives to agreement."""
from itertools import product
import unittest

import numpy as np

from .gate import Latch, Meter, deliver, fire, project, report
from .risk import bounds, single, threshold_frontier
from .trial import profiles, fly
from ...crossing import E0


class GateTest(unittest.TestCase):
    def test_orders_errors_and_inverse(self):
        for a,b,opposed in product((-1,0,1),(-1,0,1),(False,True)):
            u,v=Meter(a),Meter(b)
            first=deliver(Latch(),0,u)
            self.assertIsNone(project(first))
            self.assertEqual(fire(first,opposed),first)
            before=deliver(first,1,v)
            other=deliver(deliver(Latch(),1,v),0,u)
            self.assertEqual(before,other)
            after=fire(before,opposed)
            self.assertEqual(fire(after,opposed,inverse=True),before)
            self.assertEqual(project(after),a if a==(-b if opposed else b) else 0)
            for good in (a,-b if opposed else b):
                if good:
                    self.assertIn(project(after),(0,good))
        self.assertEqual(report(-1,1,True),-1)  # Both can be wrong.

    def test_access(self):
        a,b=[deliver(Latch(),0,Meter(x)) for x in (2,-2)]
        self.assertEqual(project(a),project(b))
        def continue_with(s,v):
            return fire(deliver(s,1,v),True)
        v=Meter(-2)
        self.assertNotEqual(project(continue_with(a,v)),project(continue_with(b,v)))
        self.assertEqual(continue_with(a,v),continue_with(deliver(Latch(),0,Meter(2)),v))
        self.assertEqual(report(5,-5,True,pool=True),1)
        with self.assertRaises(ValueError):
            Meter(32768)

    def test_resolution(self):
        for k in range(-12,13):
            self.assertEqual(single(k/2,1.),report(round(k/4),round(k/4),False))
        self.assertEqual(single(.5),0)
        self.assertEqual(single(1.,1.),0)
        self.assertEqual(single(1.01,1.),1)

    def test_ambiguity_and_thresholds(self):
        # A conflicting word, two pure words. One fictitious history of each kind per pair.
        self.assertEqual(bounds([0,0,1,-1]),[[0,2],[1,0]])
        self.assertEqual(bounds([1,-1,1,-1]),[[0,0]])
        self.assertEqual(threshold_frontier([2,-1,-1,-3]),[[0,2],[1,0]])

    def test_shared_budget(self):
        a=profiles()["full"]
        x=np.arange(32,dtype=float).reshape(2,16)
        x=np.vstack((x,x))
        v=np.ones(len(x))
        h=np.array([0.,0.,.0001,.0001])
        w=fly(x,a,v,h,E0)
        p=fly(x/np.sqrt(2),a,v,h,E0/2)
        q=fly(x/np.sqrt(2),-a,v,-h,E0/2)
        np.testing.assert_allclose(w["value"],2*np.array(p["value"]),atol=1.e-7)
        np.testing.assert_allclose(p["value"],-np.array(q["value"]),atol=1.e-7)
        self.assertLess(max(w["error"],w["defect"]),.01)
