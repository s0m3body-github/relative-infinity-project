import unittest


class TrialConditions(unittest.TestCase):
    def test_grid_is_paired(self):
        from . import trials as t
        self.assertEqual(len(t.GRID),len(set(t.GRID)))
        for tag in t.pump.PERIODS:
            self.assertEqual({q[2] for q in t.GRID if q[0]==tag and q[3]=="intact"},set(t.GRIDS))
        with self.assertRaises(ValueError):
            t.reduce([])
        self.assertAlmostEqual(t.fitted([1,2,3,4,5,6]),1.)
        self.assertAlmostEqual(t.fitted([-1,-2,-3,-4,-5,-6]),-1.)
