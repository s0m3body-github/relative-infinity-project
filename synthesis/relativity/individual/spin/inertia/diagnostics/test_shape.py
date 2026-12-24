import unittest

from . import shape as d


class Shape(unittest.TestCase):
    def test_existing_points_remain(self):
        for radius in (5,7):
            rec=next(v for v in d.RECORDS if v["name"]==f"nominal/{radius}/roche" and v["fold"]=="all")
            q=d.inputs(rec,"brown")
            k1,k2=(d.I(d.F(z)) for z in (rec["theta"][9],rec["k2"]))
            free=d.cell(q,k1+k2,"all")
            self.assertTrue(free[0].overlaps(k1))
            self.assertTrue(free[1].overlaps(k2))
            # The sum alone leaves a family of mass ratios. Pin K1 as well.
            pinned=dict(q,box=[*q["box"][:-1],k1])
            v=d.cell(pinned,k1+k2,"all")
            point=d.point(q,k1.a+k2.a,k1.a,"all")
            self.assertIsNotNone(point)
            for outer,inner,direct in zip(free[2:],v[2:],point,strict=True):
                self.assertLessEqual(outer.a,inner.a)
                self.assertGreaterEqual(outer.b,inner.b)
                self.assertTrue(inner.overlaps(direct))
            self.assertGreater(float(free[2].high-free[2].low),.001)
            speed=d.o.speed(float(k1.low),float(k2.low),*rec["theta"][:3])
            self.assertAlmostEqual(float(v[2].low),speed["G"],places=9)
            self.assertAlmostEqual(float(v[3].low),speed["feedback"],places=9)
            self.assertLess(float(v[2].high-v[2].low),1.e-10)
            # The first cover rounded the reciprocal of a fifth power.
            D=d.F("299792.458")*d.h.r.cos_bound((90-q["inc"])*d.h.r.PI/180)
            old=10**12*192*d.h.r.PI/5/(D*D*D*D*D)
            self.assertGreater(float((old.high-old.low)/old.low),0.01)
            self.assertTrue(old.low<=q["coef"].low<=q["coef"].high<=old.high)

    def test_fields_and_covariance(self):
        self.assertEqual(len(d.RECORDS),100)
        self.assertEqual(len(d.RELEASES),7)
        self.assertEqual(d.EDGES["eclipses2"],d.F("9.044"))
        rec=next(v for v in d.RECORDS if v["name"]=="nominal/7/roche" and v["fold"]=="all")
        q=d.inputs(rec,"spectra")
        pair=d.I(d.F(rec["theta"][9])+d.F(rec["k2"]))
        self.assertIsNone(d.cell(q,pair,"all"))
        self.assertIsNotNone(d.cell(q,pair,"R2"))
