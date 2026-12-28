import unittest

import numpy as np

from .audit_study import split, sign


class WorkAudit(unittest.TestCase):
    def test_reverse(self):
        w=np.arange(256).reshape(16,16)
        w=w+w.T
        x=np.arange(16)
        y=x*(-1)**np.arange(16)
        d=split(w)
        self.assertTrue(np.array_equal(w,d["even"]+d["odd"]))
        self.assertEqual(y@w@y,x@d["reversed"]@x)
        self.assertEqual(x@d["odd"]@x,-y@d["odd"]@y)
        self.assertEqual(x@d["even"]@x,y@d["even"]@y)
        self.assertEqual([sign(t) for t in (0,-1,.49,1)],[-1,1,-1,0])
