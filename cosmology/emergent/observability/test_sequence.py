"""Check orientation, products, error geometry and withholding the calibration label."""
import itertools
import unittest
import numpy as np
from . import sequence as q


class Sequence(unittest.TestCase):
    def test_equivalence(self):
        for size in range(1,7):
            groups = {}
            for tup in itertools.product("pn",repeat=size):
                s = "".join(tup)
                r = q.products(s)
                groups.setdefault(r,set()).add(s)
                self.assertEqual(q.restore(s[0],r),s)
                self.assertEqual(q.products(q.flip(s)),r)
            self.assertEqual(len(groups),2**(size-1))
            self.assertTrue(all(len(v)==2 for v in groups.values()))

    def test_first_known(self):
        self.assertEqual(q.restore("n",q.products("pnp")),"npn")
        self.assertEqual(q.products("ppn"),"pn")

    def test_allowance_per_shot(self):
        a,b = np.zeros((2,33,2)),np.zeros((2,33,2))
        b[0,8,1],b[1,16,0] = 1.,2.
        z = q.gap((a,[.4,1.]),(b,[.4,1.]))
        self.assertAlmostEqual(z["margin"],.2)
        self.assertEqual((z["shot"],z["t"],z["channel"]),(1,3.,1))
        self.assertEqual(q.gap((a,[.6,1.]),(b,[.4,1.]))["margin"],0.)
