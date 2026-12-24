"""Separate site, step and image contributions on the same initial band."""
import unittest
import numpy as np


class ShortDrive(unittest.TestCase):
    def test_components_and_signs(self):
        from . import speed
        row=speed.contributions(.8,.75,.73,.71)
        np.testing.assert_allclose([row[x] for x in ("spatial","return","image","total")],
                                   [-.05,-.02,-.02,-.09])
        self.assertAlmostEqual(sum(row[k] for k in ("spatial","return","image")),row["total"])

    def test_step_and_gauge(self):
        from . import speed
        from ... import pump
        y=pump.propagate("fast",12,8,1024,2.,1)["position"][0]
        q=[speed.delay("fast2",12,4,h,0.,8) for h in (.22,.11,.055)]
        a=[abs(t["signed"]-y) for t in q]
        self.assertLess(a[2],a[0])
        b=[speed.delay("fast2",12,4,h,10.,8) for h in (.22,.11,.055)]
        self.assertLess(abs(q[2]["image"]-b[2]["image"]),abs(q[0]["image"]-b[0]["image"]))
