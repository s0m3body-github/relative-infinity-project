"""Signs, energy closure and independent observations for a varying electron mass."""

from fractions import Fraction as F
from itertools import pairwise
from unittest import TestCase

from cosmology.expansion_rate.acoustic.recombination.scalar import (
    bounds,
    dynamics,
    records,
)


class ElectronReservoirTests(TestCase):
    def test_equilibrium_order_holds_at_a_degenerate_crossing(self):
        states = [(F(0), F(3)), (F(2), F(2)), (F(6), F(1))]
        self.assertEqual(bounds.equilibrium_masses(states, F(2)), {2, 3})
        for low, high in ((0, 2), (2, 3), (3, 4), (4, 10)):
            self.assertLessEqual(
                max(bounds.equilibrium_masses(states, high)),
                min(bounds.equilibrium_masses(states, low)),
            )

    def test_a_second_supply_can_reverse_the_density_order(self):
        # A finite photon-like supply scales with inverse cell length to the fourth.
        self.assertEqual(bounds.two_supply_energies(1), (2, 4))
        self.assertEqual(bounds.two_supply_energies(2), (24, 18))

    def test_published_lines_share_the_date_and_frequency_calibrations(self):
        dated = records.line_fit()
        self.assertEqual(dated["lines"], 22)
        self.assertAlmostEqual(dated["coefficient_in_1e-7"], -1.85, places=2)
        self.assertAlmostEqual(dated["scaled_se_in_1e-7"], 1.20, places=2)
        self.assertLess(records.line_fit(shared_rest=True)["coefficient_in_1e-7"], 0)
        self.assertGreater(records.line_fit(controls=False)["reduced_chi_squared"], 25)

    def test_ruler_solver_and_finite_energy_budget_are_checked_independently(self):
        import json

        data = json.loads((records.HERE / "forecast.json").read_text())
        flow = data["high_rate"]
        self.assertAlmostEqual(flow["sound_drag_Mpc"], 101.54 / 0.735, places=5)
        self.assertAlmostEqual(data["ordinary"]["sound_drag_Mpc"], 142.304738, places=4)
        self.assertLess(
            abs(
                flow["work_keV"]
                + flow["kinetic_change_keV"]
                - flow["released_keV_per_nucleon"]
            ),
            1.0e-6,
        )
        self.assertLess(
            abs(data["refined"]["absorber_log_q"] - flow["absorber_log_q"]), 1.2e-8
        )
        self.assertLess(data["flight_limited"]["q_vis"] - 1, 2.0e-10)

    def test_excursion_certificate_and_the_signed_terrestrial_force(self):
        self.assertEqual(bounds.earth_eta(F(0)), 0)
        self.assertGreater(bounds.earth_eta(F(1, 1000)), F(1, 10**14))
        lo = bounds.eta_floor(F("1.027"), 1500)
        self.assertIsInstance(lo, F)
        self.assertGreater(lo, F(3, 10**14))
        self.assertEqual(bounds.eta_floor(F(1), 1500), 0)

    def test_ground_state_of_the_free_scalar_and_energy_recipient(self):
        model = dynamics.Background()
        zero = dynamics.history(0.0, model, steps=160)
        self.assertEqual(zero[-1].log_mass, 0)
        self.assertEqual(zero[-1].kinetic, 0)
        fine = dynamics.history(6.0, model, steps=512)
        coarse = dynamics.history(6.0, model, steps=256)
        initial, final = fine[0], fine[-1]
        self.assertAlmostEqual(final.log_mass, 0, places=10)
        self.assertGreater(initial.log_mass, 0.03)
        self.assertGreater(final.work, final.kinetic)
        self.assertLess(abs(dynamics.ledger_error(fine)), 1e-8)
        self.assertAlmostEqual(coarse[0].log_mass, initial.log_mass, places=8)
        self.assertTrue(all(b.log_mass <= a.log_mass for a, b in pairwise(fine)))

    def test_exact_finite_contact_and_expanding_cell(self):
        from cosmology.expansion_rate.acoustic.recombination.scalar import contact

        # Reduced units: one cell, three electrons, an initially quiet field.
        self.assertEqual(
            contact.contact_balance(3, F(1), F(0), F(-1), F(2), F(11, 6)), 0
        )
        self.assertEqual(contact.expansion_work(F(-1), F(1), F(2)), F(1, 4))
        checks = contact.compare()
        self.assertLess(checks[-1]["max_ledger_error"], 1e-12)
        self.assertLess(checks[-1]["absorber_difference"], 1.2e-8)
        self.assertLess(
            checks[-1]["absorber_difference"], checks[0]["absorber_difference"] / 10
        )

    def test_report_uses_the_methanol_fit_and_keeps_both_distance_scales(self):
        from simulator.evidence import evaluate

        (r,) = evaluate(case="methanol-electron-history")
        self.assertEqual((r["status"], r["standard"]["status"]), ("GAP", "PASS"))
        p = r["comparison"]["points"][0]
        self.assertEqual((p["observed"], p["observed_se"]), (-1.8, 1.2))
        # The observed quantity is the signed red-positive velocity slope on K_mu.
        self.assertGreater(p["hajduch"], 10000)
        self.assertLess(r["physical_delta_mu"], 0)
        self.assertGreater(r["flight_check"]["trial_eta"], 1e-8)
        self.assertLess(r["flight_check"]["observed_eta"], 0)
        self.assertTrue(r["red_giant_allows_zero"])
        self.assertLess(records.remaining_fraction(), F(16, 10**6))
