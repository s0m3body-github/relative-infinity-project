"""Spatial potential, finite shape and frozen phase comparisons."""
import unittest
import numpy as np
from . import potential as v


class Potential(unittest.TestCase):
    def test_force(self):
        for kind in ("common","prior","axis"):
            z = v.identity(kind)
            self.assertLess(z["equation"],2.e-12)
            self.assertLess(z["derivative"],2.e-12)

    def test_centroid(self):
        for name in v.SHAPES:
            q,w = v.sector(name,6)
            self.assertAlmostEqual(w.sum(),1.,places=12)
            self.assertLess(max(abs(w@q-[v.CENTRE,0.,0.])),1.e-12)

    def test_clock(self):
        r = v.kernel(192,"common")
        u = v.pencil(r,.002,"full",6,"base",84)
        z = np.array([-.96,-.3,-.17,-.03,0.,.03,.17,.3,.96])
        q = u(z)
        reference = np.array([v.phase.sector_kernel(x) for x in z])
        self.assertLess(float(max(abs(q-reference))),1.e-4)
        self.assertLess(float(max(abs(q-q[::-1]))),2.e-11)
