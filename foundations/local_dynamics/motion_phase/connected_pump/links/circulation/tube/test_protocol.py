"""Check the frozen observation, including mixing before the fit."""
import unittest
import numpy as np


class Protocol(unittest.TestCase):
    def test_mix_before_fitting(self):
        from . import camera, study
        x = np.arange(-32., 32., .05)
        a = np.array([np.exp(-.5*((x-t)/5.)**2) for t in (0., 1., 2.)])
        b = np.array([np.exp(-.5*((x+2*t)/8.)**2) for t in (0., 1., 2.)])
        frames = [camera.project(x, q, 3., 0.) for q in (a, b)]
        combined = study.combine(frames, [.25, .75])
        y = camera.observe(x, .25*a+.75*b, 3., 0.)
        for k in ("moment", "camera", "width_px"):
            self.assertAlmostEqual(combined[k], y[k], delta=2.e-6)
        self.assertGreater(abs(combined["camera"]-(.25-.75*2)), .001)

    def test_sign_and_consistent_calibration(self):
        from . import study
        report = study.compare("5", dict(camera=1., moment=.97, width_px=3.7))
        self.assertAlmostEqual(report["camera_effect"], .03)
        self.assertGreater(report["z"], 3.9)
        self.assertTrue(report["width_within_one"])
        with self.assertRaises(ValueError):
            study.combine([], [])
        self.assertEqual(study.config("nominal")["ratio"], .15)
        self.assertEqual(study.config("nominal")["depths"], [30, 30])
        self.assertEqual(study.config("small")["n"], 20)
        self.assertEqual(study.config("large")["n"], 48)

    def test_detector_has_no_velocity_feedback(self):
        from . import study
        result = study.run("2.5", "small", "local")
        self.assertLess(result["error"], 1.e-8)
        self.assertLess(result["tail"]["20"], 1.e-4)
        self.assertLess(result["initial_asymmetry"], 1.e-4)
        self.assertTrue(all(k in result["profiles"] for k in ("10", "20", "equal")))
        self.assertEqual(len(result["profiles"]["20"]["frame"]["counts"]), 3)
        row = result["profiles"]["20"]["comparison"]
        self.assertIn("fit_residual_norm", row)
        self.assertAlmostEqual(row["residual"], row["camera"]-.5127561604323363)
