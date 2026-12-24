import math
import unittest
from unittest.mock import patch

from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
)
from rip_queue import williams_reduction


class DetectorReductionChecks(unittest.TestCase):
    def test_signed_corrections_keep_the_radial_phase_and_spin_labels(self):
        source = [[2, 6, [0.5, 0.25], [-0.5, 0.75], [0, -1]]]
        delta = [[2, 6, [-0.125, -0.5], [0.25, 0.125]]]
        actual = williams_reduction.corrected_columns(source, delta)
        self.assertEqual(actual, [[2, 6, [0.375, -0.25], [-0.25, 0.875], [0, -1]]])
        self.assertEqual(source[0][2], [0.5, 0.25])
        with self.assertRaisesRegex(ValueError, "labels"):
            williams_reduction.corrected_columns(source, [[2, 5, *delta[0][2:]]])
        with self.assertRaises(ValueError):
            williams_reduction.corrected_columns(source, [])

    def test_mixed_sector_choices_include_shifts_that_cancel_in_the_full_solve(self):
        old = {str(j): 0 for j in range(113)}
        new = dict(old)
        new.update({"5": 3, "6": -3})

        def detector(run):
            return {"summed": sum(run["partials"]["54.4"].values()) ** 2}

        before, after = ({"partials": {"54.4": rows}} for rows in (old, new))
        with patch.object(williams_reduction, "SECTORS", range(5, 7)), patch.object(
            williams_reduction, "reading", side_effect=detector
        ):
            self.assertEqual(williams_reduction.mixed_solver_ranges(before, after), {"summed": [0, 9]})
            new["4"] = 1
            with self.assertRaisesRegex(ValueError, "unaudited"):
                williams_reduction.mixed_solver_ranges(before, after)


class PhaseChecks(unittest.TestCase):
    def test_fallback_is_distinct_from_an_independent_column_agreement(self):
        from rip_queue.campaign import disposition

        self.assertEqual(
            disposition(["gmres", "direct-fallback"], 0, 0, 0),
            "shared direct solve for at least one spin",
        )
        self.assertEqual(
            disposition(["gmres", "gmres"], 0, 1e-14, 0), "independent columns agree"
        )
        self.assertEqual(
            disposition(["gmres", "gmres"], 1e-5, 0, 0), "numerical discrepancy"
        )
        self.assertEqual(
            disposition(["gmres", "gmres"], 0, 3e-6, 0), "numerical discrepancy"
        )
        with self.assertRaisesRegex(ArithmeticError, "finite"):
            disposition(["gmres", "gmres"], math.nan, 0, 0)

    def test_exact_cuts_include_tangent_and_arcs_across_signed_boundary(self):
        self.assertEqual(band_phase.intervals([(-1, 1, 0)]), [(0.0, 0.0)])
        self.assertEqual(band_phase.intervals([(-2, 1, 0)]), [])
        result = band_phase.intervals([(0, -1, 0)])
        for actual, expected in zip(result, [(-180, -90), (90, 180)], strict=True):
            for x, y in zip(actual, expected, strict=True):
                self.assertAlmostEqual(x, y)
        z = complex(0.9, -0.17)
        d = complex(-0.2, 0.5)
        w = 0.37
        for deg in (-160, -45, 0, 85, 180):
            t = math.radians(deg)
            self.assertAlmostEqual(
                band_phase.value(band_phase.intensity(z, d, w), deg),
                w * abs(z + complex(math.cos(t), math.sin(t)) * d) ** 2,
            )

    def test_100_degree_sum_and_split_share_a_small_phase_interval(self):
        proof = band_phase.preflight()
        ((lo, hi),) = proof["common_degrees"]
        self.assertAlmostEqual(lo, -47.14, places=2)
        self.assertAlmostEqual(hi, -43.91, places=2)
        self.assertLess(lo, -45)
        self.assertGreater(hi, -45)
        for t in proof["targets"].values():
            self.assertLess(t["baseline"]["summed"], 0.00542)
            self.assertTrue(0.00542 < t["minus_45"]["summed"] < 0.00660)
            self.assertTrue(1.54 < t["minus_45"]["s_over_p"] < 2.02)

    def test_panel_retains_all_printed_rows_and_joint_controls(self):
        fixed = ((0.0038, 0, 0), (0.0022, 0, 0))
        with patch.object(band_phase, "angular_coefficients", return_value=fixed):
            report = band_phase.panel(None)
        from collections import Counter

        self.assertEqual(
            Counter(r["observable"] for r in report["rows"]),
            {"summed": 11, "two_s": 22, "two_p": 11, "s_over_p": 11},
        )
        self.assertEqual(report["anchor_and_joint_control_degrees"], [(-180, 180)])
        self.assertEqual(report["all_reference_passing_degrees"], [])
        self.assertTrue(report["individual_conflicts_with_anchor"])
