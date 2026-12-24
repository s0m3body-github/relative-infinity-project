"""Material contacts, reflection ports and public microwave scattering records."""

from fractions import Fraction as F
from unittest import TestCase


class MaterialMirrorTests(TestCase):
    def test_equal_capacitors_read_the_even_or_odd_material_mode(self):
        from gravity.spherical_collapse.material_mirror import contact

        self.assertEqual(contact.pair_weights(1), (2, 0))
        self.assertEqual(contact.pair_weights(-1), (0, 2))
        self.assertEqual(contact.pair_weights(F(3, 5)), (F(8, 5), F(2, 5)))
        self.assertEqual(contact.pair_weights(1, imbalance=F(1, 2)), (F(9, 5), F(1, 5)))
        self.assertEqual(contact.pair_weights(1, coherence=0), (1, 1))

    def test_mirror_on_an_intact_guide_selects_both_return_paths(self):
        from gravity.spherical_collapse.material_mirror import contact

        for widths, expected in (
            ((1, 1, 0, 0), (0, 1, 0, 0)),
            ((1, 0, 1, 0), (0, 0, 1, 0)),
            ((1, 0, 9, 0), (F(16, 25), 0, F(9, 25), 0)),
            ((1, 1, 1, 1), (F(1, 4),) * 4),
        ):
            result, lost = contact.resonant_probabilities(widths)
            self.assertEqual(result, expected)
            self.assertEqual(lost, 0)
        p, lost = contact.resonant_probabilities((1, 1, 0, 0), 2)
        self.assertEqual((p, lost), ((F(1, 4), F(1, 4), 0, 0), F(1, 2)))

    def test_fixed_frequency_band_can_suppress_the_alternating_port_only_with_spatial_selection(
        self,
    ):
        from gravity.spherical_collapse.material_mirror.contact import band_ratio

        lo, hi = band_ratio(F(3, 5), "even")
        self.assertLessEqual(lo, F(1, 9))
        self.assertGreaterEqual(hi, F(1, 9))
        self.assertLess(hi - lo, F(1, 10**18))
        self.assertEqual(band_ratio(F(1, 1000), "point"), (1, 1))
        self.assertLess(band_ratio(F(1, 1000), "even")[1], F(1, 3_999_990))

    def test_unresolved_even_and_odd_transitions_restore_a_local_port(self):
        from gravity.spherical_collapse.material_mirror.contact import dimer_response

        self.assertEqual(dimer_response(2, 0, 1), (F(1, 2), 0))
        self.assertEqual(dimer_response(2, 1, 1), (F(2, 3), F(1, 3)))

    def test_stokes_phase_curve_uses_disjoint_controls_and_both_incident_ports(self):
        from quantum.energy_exchange.directional_scattering import data
        from simulator.evidence import evaluate

        rows = data.scan()
        self.assertEqual(len(rows), 4 * 61)
        self.assertEqual({r.port for r in rows}, {"S11", "S12", "S21", "S22"})
        self.assertEqual(sum(r.split == "calibration" for r in rows), 16)
        self.assertEqual(sum(r.split == "test" for r in rows), 224)
        (case,) = evaluate(case="microwave-mirror-phase")
        self.assertEqual(len(case["comparison"]["points"]), 224)
        self.assertTrue(
            all(x["observed_se"] is None for x in case["comparison"]["points"])
        )

    def test_passive_relaxation_is_calibrated_with_the_other_spectroscopic_observable(
        self,
    ):
        from quantum.energy_exchange.directional_scattering import passive

        dataset = passive.markers()
        self.assertEqual(sum(r["observable"] == "splitting" for r in dataset), 15)
        self.assertEqual(sum(r["observable"] == "decay" for r in dataset), 89)
        g, rows = passive.forecast()
        self.assertTrue(1.7 < g < 2.3)
        self.assertTrue(all(abs(r[0] - 4.645) > 0.01 for r in rows))
        self.assertGreater(len(rows), 70)

    def test_termination_erases_parity_selectivity_of_a_one_colour_bulk_wave(self):
        from gravity.spherical_collapse.material_mirror.contact import end_overlap

        for detuning in (0, F(1, 2), F(-2, 3)):
            self.assertEqual(end_overlap(detuning, 2, 1), end_overlap(detuning, 2, -1))
