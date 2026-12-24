import unittest

from . import scale as s


class Scale(unittest.TestCase):
    def test_constraint_conversion(self):
        for power in (1,3,5):
            for value in (s.F(1,2),s.F(1),s.F(65,64)):
                q=value**power
                self.assertEqual(s.cut(3,3*q,6*q,power)[0],value**15)
        self.assertEqual(s.intersection({"x":(1,2),"y":(2,3)})["status"],"contact")
        self.assertEqual(s.intersection({"x":(1,2),"y":(3,4)})["status"],"excluded")

    def test_fixed_ratio(self):
        for k in (s.F(63,64),s.F(65,64),2):
            a=s.o.speed(616.,320.,.22,.08,85.)
            b=s.o.speed(616.*float(k),320.*float(k),.22,.08,85.)
            self.assertAlmostEqual(b["G"],float(k**5)*a["G"],places=10)
            self.assertAlmostEqual(b["feedback"],a["feedback"],places=12)
            self.assertNotAlmostEqual(b["G"],float(k**3)*a["G"],places=3)

    def test_limits(self):
        self.assertEqual(len(s.RECORDS),100)
        self.assertEqual(set(s.NOISE_IDS),set(s.ARCHIVE["inputs"]))
        for radius in (5,7):
            row=next(z for z in s.OPTICS.values() if
                     z["name"]==f"nominal/{radius}/roche" and z["fold"]=="all")
            q=s.allowed(row,"spectra","prompt","eclipses2","all")
            self.assertEqual(q["status"],"excluded")
            if radius==7:
                self.assertEqual(q["upper"],"R2")
