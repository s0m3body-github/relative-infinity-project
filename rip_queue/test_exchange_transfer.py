import unittest
import numpy as np


class Transfer(unittest.TestCase):
    def test_clock_calibration_can_leave_held_sign_undetermined(self):
        from .clock_crosslab import transfer

        pulls = np.array([[0.0, 0.0, 5.0], [-4.0, 4.0, 8.0]])
        out = transfer(pulls, np.zeros_like(pulls), [0], [1])
        self.assertEqual(out["rows"][0]["classification"], "ambiguous")
        self.assertLessEqual(out["rows"][0]["range"][0], -4)
        self.assertGreaterEqual(out["rows"][0]["range"][1], 4)
        self.assertAlmostEqual(sum(out["training_weights"]), 1.0)

    def test_clock_interval_widening_cannot_cause_exclusion(self):
        from .clock_crosslab import transfer

        a = np.array([[2.1, 3.0], [1.0, 2.0]])
        self.assertFalse(transfer(a, np.zeros_like(a), [0], [1])["train_feasible"])
        self.assertTrue(transfer(a, np.full_like(a, 0.2), [0], [1])["train_feasible"])
