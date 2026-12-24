"""Preserve the coarse decision and test a different cell readout against it."""
import unittest
from . import pair as p, moments as m, grid


class Moments(unittest.TestCase):
    def test_false_drift_at_128(self):
        rows = m.estimates("111", .5, "axis", 4, 1., 0, 128, 0, False)
        original = rows[0]
        self.assertAlmostEqual(original["g"], -2.489495324553578e-6, delta=1.e-13)
        self.assertEqual(grid.membership(original["g"]), (False,True))
        self.assertGreaterEqual(original["radius"], abs(original["g"]))
        self.assertEqual(grid.membership(rows[1]["g"]), (True,True))
        self.assertLess(abs(rows[1]["g"])+rows[1]["radius"], 5.e-7)

    def test_gap_in_one_cell(self):
        args = ("000",2.01,"axis",1,1.,0,8,1)
        self.assertGreater(m.estimates(*args,False)[0]["loss"], 0.)
        self.assertEqual(m.estimates(*args,True)[0]["loss"], 0.)

    def test_signed_bounds(self):
        for mode in p.MODES:
            for k in (1,4,8):
                for a in (.8,1.25):
                    exact = p.state(mode,.5,"body",k,a)
                    for split in (False,True):
                        rows = m.estimates(mode,.5,"body",k,a,1,8,1,split)
                        for row in rows.values():
                            self.assertLessEqual(abs(row["g"]-exact["g"]),row["radius"]+1.e-12)
                            self.assertLessEqual(abs(row["loss"]-exact["loss"]),row["bound"]+1.e-12)
                        if split:
                            self.assertAlmostEqual(rows[2*k]["g"], exact["g"], delta=1.e-12)
                            self.assertAlmostEqual(rows[2*k]["loss"], exact["loss"], delta=1.e-12)

    def test_no_decision_at_boundary(self):
        band = [-1.,1.]
        self.assertIsNone(m.decision(.99,.1,band))
        self.assertIs(m.decision(-1.5,.1,band),False)
        self.assertIs(m.decision(.2,.3,band),True)
