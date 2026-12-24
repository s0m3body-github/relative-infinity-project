"""Refactoring guards. The observation and GR columns cannot set a prediction."""
import json
import unittest
from . import readings as a


class Readings(unittest.TestCase):
    def test_exact_weak_coefficients_and_no_identity_fallback(self):
        self.assertEqual(a.weak(), (1,1,1))
        self.assertAlmostEqual(a.mass_ratio(), 1.)
        self.assertAlmostEqual(a.lift(), 3.598, delta=.01)
        self.assertRaises(ValueError,a.read,"unknown",{})

    def test_unrelated_calibration_cannot_move_a_prediction(self):
        for case in ("raised-clock","capture-mass-energy","hydrogen-3s-low-pressure-repeat"):
            row = a.registered("ideal",case)
            before = a.read(case,row)[0]
            p = row["comparison"]["points"][0]
            p.update(observed=10**6,standard=10**6,hajduch=10**6)
            after,passed,_ = a.read(case,row)
            self.assertEqual(before,after)
            self.assertFalse(passed)

    def test_no_promotion(self):
        rows = json.loads((a.coverage.HERE/"coverage.json").read_bytes())["entries"]
        v = a.partition(rows,{})
        self.assertEqual(len(v["remaining"]),len(rows))
        self.assertFalse(v["shared"])
        self.assertEqual(len(rows),82)
        self.assertEqual(a.partition(rows,{"j0651-quarter-stellar-clock":
                         dict(passed=False,components=[],conditional=False,aliases=[])})["shared"],[])

    def test_solar_and_shadow_control(self):
        self.assertLess(a.critical()[1],.01)
        self.assertGreater(a.critical()[1],0)
        self.assertEqual(a.critical()[0],0.)
        self.assertLess(a.world.Frame(.5).speed,1)
