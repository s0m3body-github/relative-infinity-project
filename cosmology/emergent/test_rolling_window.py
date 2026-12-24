"""The fixed ring and its exactly rescaled counterpart."""
import unittest
import numpy as np
from . import rolling_window as w


class Window(unittest.TestCase):
    def test_scale(self):
        for L in (48,96):
            for m in (.62,1.3):
                v = w.frequency("AB",L,m)
                self.assertAlmostEqual(v,m*w.frequency("AB",L*m,1.),delta=1.e-7)

    def test_initial(self):
        for pair in ("AB","XY"):
            a = w.q.launch(pair,48,8,"rolling",0.)
            self.assertAlmostEqual(w.frequency(pair,48,1.),a.w[0],delta=1.e-7)

    def test_free(self):
        for kind in ("rise","fall"):
            d = w.trial("AB_48_"+kind+"_end_10")
            self.assertAlmostEqual(d["ideal"],d["closed"],delta=1.e-10)
