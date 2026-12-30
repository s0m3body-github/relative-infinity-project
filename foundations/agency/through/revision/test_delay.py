import unittest
from . import delay as d


class Deadlines(unittest.TestCase):
    def test_equal_and_opposite(self):
        for v in d.limits(0).values():
            self.assertAlmostEqual(v, 2.)
        for v in d.limits(1).values():
            self.assertAlmostEqual(v, 8**.5)

    def test_strict_order(self):
        v = list(d.limits(.5).values())
        self.assertTrue(2 < v[0] < v[1] < v[2])
        self.assertAlmostEqual(v[0], 5**.5)
        self.assertAlmostEqual(v[2], 1+2**.5)

    def test_physical_readings(self):
        for q in (0., .18, .5, .72, 1.):
            for mode, value in d.limits(q).items():
                row = d.direct(q,mode)
                self.assertAlmostEqual(row["mean"],value)
                self.assertAlmostEqual(row["mass"],1.)
                if mode != "early":
                    self.assertLess(row["drift"],1e-12)

    def test_exact(self):
        for j in (0, 1, 50, 72, 99, 100):
            for m,(a,b) in d.intervals(d.F(j,100)).items():
                self.assertLess(b-a,d.F(1,2**90))
                self.assertAlmostEqual(float(b),d.limits(j/100)[m])
        self.assertFalse(d.better((d.F(1),d.F(2)),(d.F(1),d.F(2))))

    def test_all_reversed(self):
        self.assertLess(d.quality(32), 0)
        row = d.one(50)["noisy"]["32"]
        self.assertLess(row["scores"]["retained"],0)
        self.assertFalse(row["early_beats_retained"])
        self.assertFalse(row["crosses"])
        self.assertEqual(d.scale((d.F(1),d.F(3)),d.F(-1,2)), (d.F(-3,2),d.F(-1,2)))
