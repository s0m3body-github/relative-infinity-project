import unittest


class SpinExposure(unittest.TestCase):
    def test_interpolate_in_energy_and_forbid_extrapolation(self):
        from quantum.energy_exchange.simultaneous_drives.exposure.records import weights

        self.assertEqual(weights([0.0, 1.0, 4.0], 2.5), [0.0, 0.5, 0.5])
        self.assertEqual(weights([0.0, 1.0, 4.0], 4.0), [0.0, 0.0, 1.0])
        with self.assertRaises(ValueError):
            weights([0.0, 1.0, 4.0], 4.1)

    def test_shared_reference_covariance(self):
        from quantum.energy_exchange.simultaneous_drives.exposure.records import (
            residual_covariance,
        )

        a = residual_covariance(
            [[0.0, 0.5, 0.5], [0.0, 0.0, 1.0]], [2.0, 3.0, 4.0], [1.0, 2.0, 3.0]
        )
        self.assertAlmostEqual(a[0][1], 2**2 + 0.5 * 4**2 + 1**2)
        self.assertAlmostEqual(a[0][0], 2**2 + 0.25 * (3**2 + 4**2) + 1**2 + 2**2)

    def test_plot_selection_preserves_every_original_record(self):
        from simulator.evidence import evaluate

        (out,) = evaluate(case="spin-pulse-exposure")
        self.assertEqual(len(out["comparison"]["points"]), 144)
        self.assertEqual(out["status"], "GAP")
        subset = out["published_selection"]
        self.assertEqual(
            (subset["n"], subset["separate_zeros_five_spins"]["n"]), (138, 115)
        )
        self.assertLess(subset["rms_kHz"], subset["peak_only_rms_kHz"])
        self.assertGreater(subset["chi_square"], subset["n"] * 2)
        self.assertLess(
            subset["by_spin"]["Q4"]["amplitude_minus_duration_zero_kHz"], -1000.0
        )
        self.assertEqual(out["comparison"]["max_abs_model_difference"], 0.0)


class LunarInterior(unittest.TestCase):
    def test_frozen_records_keep_unknown_errors_and_share_material(self):
        from simulator.evidence import evaluate

        (out,) = evaluate(case="lunar-interior-rotation")
        rows = out["comparison"]["points"]
        self.assertEqual(
            (len(rows), sum(r["observed_se"] is None for r in rows)), (79, 6)
        )
        m = out["contrast"]
        self.assertEqual(m["both"]["nights"], 25)
        self.assertLess(m["both"]["equal_night_rms_m"], m["core"]["equal_night_rms_m"])
        self.assertLess(m["core"]["equal_night_rms_m"], m["rigid"]["equal_night_rms_m"])
        self.assertEqual(out["status"], "GAP")
        self.assertLess(m["de421"]["equal_night_rms_m"], 0.10)
        self.assertEqual(out["comparison"]["max_abs_model_difference"], 0.0)
        self.assertLess(out["step_halving_rms_m"]["both"], 0.002)
