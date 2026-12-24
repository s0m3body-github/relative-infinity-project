"""Binding inertia, passive weight, and the experimental calibrations that separate them."""

import unittest
from fractions import Fraction as F


class ChargedBinding(unittest.TestCase):
    def test_constituents_and_transverse_field_under_a_boost(self):
        from gravity.material_universality.charged_binding.dynamics import boosts

        rows = boosts()
        for r in rows:
            self.assertEqual(r["stress"], 0)
            self.assertEqual(r["moving_energy"], r["binding_energy"])
            self.assertEqual(r["passive_energy"], r["binding_energy"])
        p = [r for r in rows if r["orbital"] == "2p0"]
        self.assertNotEqual(p[0]["kinetic_only"], p[1]["kinetic_only"])
        self.assertNotEqual(p[0]["kinetic_only"], p[0]["binding_energy"])

    def test_primitive_flux_probe_and_finite_cutoff(self):
        from gravity.material_universality.charged_binding.flux import loop_test

        r = loop_test()
        self.assertEqual(r["interior_sum"], r["electric_strength"] * 4)
        self.assertEqual(r["boundary_error_after_correction"], 0)
        self.assertEqual(r["magnetic_contribution"], 0)
        self.assertEqual(r["contact_loop_change"], 0)
        self.assertNotEqual(r["contact_binding_change"], 0)
        self.assertEqual(r["reflected_power"], F(1, 9))

    def test_same_speed_does_not_fix_binding_weight(self):
        from gravity.material_universality.charged_binding.dynamics import dilation

        r = dilation()
        self.assertEqual(r["balanced_ratio"], r["lapse"])
        self.assertEqual(r["unchanged_light_product"], 1)
        self.assertNotEqual(r["modified_ratio"], r["lapse"])
        self.assertEqual(r["subtracted_contact_at_separation"], 0)
        self.assertNotEqual(r["contact_1s"], r["contact_2s"])

    def test_held_out_molecular_ratios_and_carbon_references(self):
        from gravity.material_universality.charged_binding.records import (
            mass_record,
            mass_transfer,
        )

        for ion in ("HD+", "H2+"):
            r = mass_record(ion)
            self.assertEqual(r["status"], "PASS")
            self.assertEqual(r["standard"]["status"], "PASS")
        r = mass_transfer()
        self.assertGreater(r["carbon_leverage_eV"][0], 200)
        self.assertLess(abs(r["carbon_leverage_eV"][1]), 0.1)
        self.assertTrue(abs(r["molecular_coefficient"] - 1) < 0.02)

    def test_independent_ionization_sums_and_free_fall(self):
        from gravity.material_universality.charged_binding.shells import gravitation

        r = gravitation()
        self.assertGreater(r["elements"]["Pt"]["ionization_eV"], 400000)
        self.assertEqual(r["elements"]["Pt"]["stages"], 78)
        self.assertGreater(r["materials"]["Ti-Pt"]["fraction_difference"], 0)
        self.assertLess(r["one_coefficient_se"], 1e-8)

    def test_open_charge_transfers_recover_the_hidden_work(self):
        from gravity.material_universality.charged_binding.open_charge import (
            compare_heights,
        )

        balanced = compare_heights(F(0))
        contact = compare_heights(F(2, 7))
        self.assertEqual(balanced["configurations"], 80)
        self.assertEqual(balanced["reachable"], 80)
        self.assertEqual(balanced["gap_error_bound"], 0)
        self.assertEqual(contact["closed_flux_signal"], 0)
        self.assertGreater(contact["open_transfer_signal"], 0)
        self.assertEqual(contact["reconstruction_error"], 0)
        self.assertEqual(contact["phase_matrix_error"], 0)
        self.assertLessEqual(contact["diagonal_range"], contact["gap_error_bound"])
        phase = compare_heights(F(0), phase_contact=F(1, 11))
        self.assertEqual(phase["open_transfer_signal"], 0)
        self.assertGreater(phase["phase_signal"], 0)
        self.assertGreater(phase["gap_error_bound"], 0)

    def test_signed_charge_work_and_unrestricted_composition_fit(self):
        from gravity.material_universality.charged_binding.shells import (
            gravitation,
            rb_k_fall,
        )

        r = gravitation()
        self.assertGreater(r["three_coefficient_se"][2], 10 * r["one_coefficient_se"])
        self.assertTrue(abs(r["held_out_rb_k"]["pull"]) < 2)
        rb = rb_k_fall()
        self.assertEqual(rb["status"], "PASS")
        self.assertEqual(rb["standard"]["status"], "PASS")
        self.assertLess(rb["unit_shell_eta"], 0)

    def test_mobile_quantum_pair_requires_different_separation_work(self):
        from gravity.material_universality.charged_binding.separation import (
            separation_work,
        )

        balanced = separation_work(F(0))
        contact = separation_work(F(2, 7))
        self.assertEqual(balanced["lower_height"], balanced["upper_height"])
        self.assertGreater(balanced["upper_height"][0], 0)
        self.assertLess(contact["normalized_change"][1], -F(1, 100))
        self.assertLess(
            contact["normalized_change"][1] - contact["normalized_change"][0],
            F(1, 10**8),
        )
