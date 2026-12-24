"""Finite waveguide, retarded material response and parity-selective detector."""

from unittest import TestCase


class MirrorPropagationTests(TestCase):
    def test_passive_reflection_reaches_the_expected_time_window(self):
        from .echo import run_echo

        for mirror, detector, window in (
            ("point", "fast", (250, 400)),
            ("matched", "ordinary", (1360, 1540)),
        ):
            result, _ = run_echo(128, mirror, detector)
            self.assertGreater(result["echo_energy"], 0.01)
            self.assertLess(window[0], result["peak_ticks"])
            self.assertGreater(window[1], result["peak_ticks"])

    def test_full_line_green_function_agrees_with_uniform_analytic_density(self):
        import numpy as np

        from .guide import projected_green

        def speed(r):
            return np.full_like(r, -1.5)

        vectors = np.eye(9)[:, [2, 5]]
        for w in (-3.0, 0.0, 3.0):
            g = projected_green(np.arange(9) / 8, speed, w, vectors)
            self.assertAlmostEqual(g[0, 0].imag, -((12**2 - w**2) ** -0.5))
            self.assertAlmostEqual(g[1, 1], g[0, 0])
            self.assertAlmostEqual(g[0, 1], -g[1, 0])

    def test_pulse_uses_a_field_generated_inward_from_one_boundary_mass(self):
        from fractions import Fraction

        from .echo import run_echo
        from .guide import shell_counts

        first, slots, counts = shell_counts(64, 4096)
        self.assertEqual(
            list(counts),
            [round(Fraction(640 * 4096, j)) for j in range(first, first + len(counts))],
        )
        first, slots, counts = shell_counts(64, "exact")
        self.assertTrue(
            all(j * count == 640 * slots for j, count in enumerate(counts, first))
        )
        row, _ = run_echo(128, "point", "fast", slots=4096)
        self.assertGreater(row["on_gate_energy"], 0.8)
        self.assertLess(row["peak_ticks"], 350)

    def test_falling_source_and_two_contact_receiver_record_the_excitation(self):
        from gravity.spherical_collapse.falling_exchange.receiver import local_signal

        r = local_signal(4, "0.727353", launch="even", detector="even")
        self.assertGreater(r["detected"].low, 0)
        self.assertTrue(r["final_norm"].contains(1))

    def test_comoving_source_releases_into_a_passive_material_receiver(self):
        from .falling import moving_pulse

        r = moving_pulse(8, 197000, "point", "odd", "bulk")
        self.assertLess(r["radius_after_gate"], r["radius_at_emission"])
        self.assertGreater(
            r["radius_after_gate"], r["radius_at_emission"] - r["spacing"]
        )
        self.assertLess(r["radius_at_emission"], 1)
        self.assertGreater(r["detection_probability"], 0.001)
        self.assertLess(abs(r["norm_balance"] - 1), 0.0005)

    def test_equal_proper_carriers_accumulate_the_falling_source_phase(self):
        from .falling import moving_pulse

        r = moving_pulse(8, 197000, "point", "odd", "bulk", proper_frequency=4000.0)
        self.assertGreater(r["detuning_phase_radians"], 1.0)
        self.assertGreater(r["detection_probability"], 0.001)
        self.assertLess(abs(r["norm_balance"] - 1), 0.0005)
