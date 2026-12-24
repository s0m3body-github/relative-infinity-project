import unittest

import numpy as np


class Refinement(unittest.TestCase):
    def test_isolate_errors(self):
        from . import refine as f
        q = f.r.spec(f.IDS[0])
        self.assertNotEqual(q["model"],"phase")
        a,w,c = f.r.run(q,10,64)
        self.assertAlmostEqual(c["ground"][0]["ground_any"],1-abs(f.r.transport(q,10,64)[0][0,0,0])**2)
        err = f.delta(a,w,a,w)
        self.assertEqual(err["all"],0.)
        self.assertEqual(err["width"],0.)
        y = {k:x.copy() for k,x in a.items()}
        y["long"][2,11] += .125
        self.assertAlmostEqual(f.delta(a,w,y,w)["outer"],.125)
        self.assertEqual(len(f.IDS),324)
        with self.assertRaises(ValueError):
            f.reduce([])

    def test_thermal_tail(self):
        from . import refine as f
        a,b = f.r.protocol.v.modes(.18,64)[:2]
        self.assertAlmostEqual(float(b.sum()),1.)
        self.assertLess(float(b[40:].sum()),1.e-9)
        np.testing.assert_allclose(a.T@a,np.eye(64),atol=1.e-12)
