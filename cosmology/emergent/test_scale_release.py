"""Independent homogeneous solutions and the maintained zero-velocity control."""
import unittest
from . import scale_release as q
import numpy as np


class Release(unittest.TestCase):
    def test_vacuum(self):
        for kind in ("displaced","rolling","coast"):
            state = q.launch("AB",48,8,kind,0.)
            q.step(state,8,8*40)
            self.assertLess(float(max(abs(state.h[1]-q.free(kind,40.)))),2.e-8)

    def test_rest(self):
        state = q.launch("AB",48,16,"joint",.00003)
        before = state.h.copy()
        q.step(state,16,16*2)
        self.assertLess(float(abs(state.h-before).max()),.0005)

    def test_reversal(self):
        a = q.launch("XY",48,16,"rolling",.0001)
        old = [x.copy() for x in (a.z,a.h,a.v)]
        q.step(a,16,40)
        q.step(a,16,-40)
        for x,y in zip((a.z,a.h,a.v),old):
            self.assertLess(float(max(abs(x-y).ravel())),2.e-11)
