import unittest

import numpy as np
from . import tagloss as t, walk


class Transfer(unittest.TestCase):
    def test_reference(self):
        z = t.forecast(0.,0.,0.)
        ref = walk.reference("ideal")
        for key in ("1D","1E",*t.s.PANELS):
            np.testing.assert_allclose(z["panels"][key],ref[key],atol=2.e-13)
        for key,row in z["returns"].items():
            np.testing.assert_allclose(row,ref["4B"],atol=2.e-13)
        self.assertAlmostEqual(z["widths"][7],13.01,delta=.02)
        x = t.forecast(.145,.055,.12)
        self.assertNotAlmostEqual(x["returns"]["undo/prior"][6],x["returns"]["fixed/prior"][6])
        self.assertGreaterEqual(x["returns"]["undo/prior"][6],x["purity"]-1.e-12)
        with self.assertRaises(ValueError):
            t.reduce([])

    def test_bounds(self):
        b = t.bounds()
        self.assertGreater(b["union"],b["upper_two_errors"])
        self.assertLess(b["union"],b["independent"])
        self.assertGreater(b["minimum_fault"],.04)
        self.assertAlmostEqual(t.forecast(1.,1.,0.)["panels"]["1D"][3],20/64)
