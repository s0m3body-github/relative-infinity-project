"""Cross the existing joint timing measurement and retain the extra eclipse criterion."""
import unittest
import numpy as np
from . import binary as b


class Timing(unittest.TestCase):
    def test_limit_and_signed_decay(self):
        old = b.OLD["selected"]["early"]["spin"]["timing"]["reference"]
        table,details = b.inertias("early","count",1024,np.array([1.]))
        solved = b.project("reference",table,np.array([1.]),"common",legacy=True)
        self.assertEqual(solved["size"],129)
        self.assertEqual(solved["counts"]["primary"],[129])
        self.assertEqual(solved["counts"]["extra"],[0])
        for name in ("decay","spin_iterative","gamma"):
            self.assertAlmostEqual(solved["signed"][name][0],old["residuals"][name],places=4)
        self.assertLess(details["error"],2.e-8)

    def test_speeds_do_not_cancel(self):
        s = np.array([.99,1.,1.01])
        table,_ = b.inertias("late","areal",512,s)
        joint = b.project("reference",table,s,"common")
        free = b.project("reference",table,s,"angular")
        self.assertEqual(joint["size"],33)
        self.assertEqual(joint["counts"]["primary"],[0,33,0])
        self.assertLess(joint["signed"]["spin_iterative"][2],joint["signed"]["spin_iterative"][0])
        self.assertLess(joint["signed"]["decay"][2],-100)
        self.assertGreater(joint["signed"]["decay"][0],100)
        self.assertLess(max(abs(z) for z in free["signed"]["decay"]),2)

    def test_retained_intervals(self):
        self.assertEqual(b.segments(np.arange(5),[True,False,True,True,False]),[[0,0],[2,3]])
