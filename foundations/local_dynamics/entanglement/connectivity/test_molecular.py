"""Check both directions before changing an observer calibration."""
import unittest


class Molecules(unittest.TestCase):
    def test_frozen_prediction(self):
        from .molecular import run
        v = run("none","3","0","flat")
        self.assertAlmostEqual(v["e_to_f"]["held"]["f"]["rms"],.25314927,places=6)
        self.assertAlmostEqual(v["f_to_e"]["held"]["e"]["rms"],.13170947,places=6)
        self.assertEqual(len(v["e_to_f"]["held"]["f"]["phase"]),17)
        self.assertEqual(len(v["f_to_e"]["held"]["e"]["phase"]),20)

    def test_physical_response(self):
        from .molecular import run
        v = run("both","5","32","precision")
        self.assertTrue(0 <= v["joint"]["gain"] <= 1)
        for k,r in v["joint"]["held"].items():
            self.assertLessEqual(max(abs(x) for x in r["predicted"]),1+1e-12)
