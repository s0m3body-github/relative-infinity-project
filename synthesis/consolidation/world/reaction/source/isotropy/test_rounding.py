"""Preserve the coarse time exclusions and the discrepant point diagnostic."""
import unittest
from . import rounding as r


class Audit(unittest.TestCase):
    def test_control(self):
        z = r.DATA
        self.assertEqual(z["original"],530)
        self.assertEqual(z["changed"],["old-"+r.CASE])
        self.assertFalse(z["missing"])
        a,b = r.archives()
        self.assertGreater(abs(a[9]-b[9]),1.e-10)
        self.assertEqual(z["columns"][9],"omit_cross")
        for i in range(15):
            if i!=9:
                self.assertLess(abs(a[i]-b[i]),1.e-10)

    def test_coarse(self):
        labels = r.coarse()
        self.assertEqual(len(labels),24)
        self.assertEqual({k for k in labels},set(v[0] for v in r.DATA["flags"] if isinstance(v,list)))
        for v in labels.values():
            self.assertLess(v[0],0.)
            self.assertGreater(v[1],0.)
            self.assertLess(max(v[2:]),v[0])

    def test_precision(self):
        modes = r.point("extended",32)
        a = r.t.response(r.point("archive",32),32,4,r.t.r.MASSES[0])
        b = r.precision(modes,32)
        self.assertLess(abs(a["positive"]["without_cross"]-b),1.e-12)
