"""Numerical and exact tests of the short-cadence spacetime cell."""

import unittest


class Refinement(unittest.TestCase):
    def test_exact_gauge_identity_for_all_phases(self):
        from .symbol import symbol, verify_gauge

        for tilt in (1, -1):
            self.assertTrue(verify_gauge(symbol(tilt), tilt))

    def test_off_grid_and_origin(self):
        from .positivity import certificate

        for tilt in (1, -1):
            result = certificate(tilt)
            self.assertGreater(result["least_positive_bound"], 0)
            self.assertTrue(result["origin"])

    def test_acoustic_normalization_and_homogeneous_drift(self):
        from .origin import verify, homogeneous, auxiliary
        from fractions import Fraction

        for tilt in (1, -1):
            self.assertGreater(Fraction(verify(tilt)["fourth_order_factor"]), 0)
            self.assertGreater(Fraction(auxiliary(tilt)), 0)
            self.assertEqual(homogeneous(tilt), "-1/4")

    def test_conserved_shear_and_incompatible_normal_load(self):
        from .source import conservation_test

        for tilt in (1, -1):
            r = conservation_test(tilt)
            self.assertEqual(r["ward_residual"], 0)
            self.assertGreater(r["broken_residual"], 0)
            from .source import evolve

            actual = evolve(tilt, 32)
            self.assertLess(
                max(
                    actual[k]
                    for k in (
                        "constraint",
                        "join",
                        "work_residual",
                        "field_work_error",
                        "material_work_error",
                    )
                ),
                1e-10,
            )
            self.assertGreater(actual["shear"], 0.01)

    def test_clock_is_a_single_closed_record(self):
        from .experiment import study

        r = study(1, 16)
        self.assertLess(r["recoil_a"] * r["recoil_b"], 0)
        self.assertLess(abs(r["momentum_residual"]), 1e-10)
        self.assertLess(abs(r["split_difference"]), 1e-10)

        self.assertLess(abs(r["retarded_echo_difference"]), 1e-8)
        from .bounds import certificate

        for tilt in (1, -1):
            limit = study(tilt, 0)["clock_change_per_G"]
            previous = None
            for cells in (16, 32, 64):
                value = study(tilt, cells, split=False)["clock_change_per_G"]
                bound = certificate(tilt, cells)["echo_to_limit"]
                self.assertLess(abs(value - limit), bound)
                if previous is not None:
                    self.assertLess(bound, previous / 3)
                previous = bound
