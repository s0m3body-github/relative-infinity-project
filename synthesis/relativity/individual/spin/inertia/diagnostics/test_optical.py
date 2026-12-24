import unittest

from . import optical as o


class Optical(unittest.TestCase):
    def test_speed_exchange_and_factor_five(self):
        pair=o.speed(617.,329.,.216,.083,86.)
        swapped=o.speed(329.,617.,.083,.216,86.,o.K[::-1])
        self.assertAlmostEqual(pair["G"],swapped["G"],places=10)
        self.assertAlmostEqual(pair["feedback"],swapped["feedback"],places=11)
        self.assertAlmostEqual(pair["G"]*32,o.speed(1234.,658.,.216,.083,86.)["G"])
        self.assertGreater(abs(pair["feedback"]-o.speed(329.,617.,.216,.083,86.)["feedback"]),.001)

    def test_preserve_rates(self):
        for aperture,expected in [(5,-8.193),(7,-8.91309)]:
            row=next(z for z in o.RECORDS if z["name"]==f"nominal/{aperture}/roche"
                     and z["fold"]=="all")
            q=o.speed(row["theta"][9],row["k2"],*row["theta"][:3])
            if aperture==7:
                self.assertAlmostEqual(-q["G"]/(1-q["feedback"]),expected,delta=1.e-4)
            self.assertLess(q["G"],-expected)
            self.assertLess(q["G"]/(1-q["feedback"]),9.044)

    def test_counts(self):
        self.assertEqual(len(o.RECORDS),260)
        self.assertEqual(sum(r["fold"]=="all" for r in o.RECORDS),20)
        self.assertEqual(sum(r["speed"]=="free" for r in o.RECORDS),100)
