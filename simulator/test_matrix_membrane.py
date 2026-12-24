"""Finite-rank certificates for two interacting spherical membrane shapes."""

from fractions import Fraction as F
from unittest import TestCase

from foundations.finite_math.matrix_membrane import membrane


class MatrixMembraneTests(TestCase):
    def test_exchange_is_the_joint_change_under_two_endpoint_controls(self):
        from foundations.finite_math.matrix_membrane import loop
        from quantum.electron_current.hajduch_electron_current import add, conj, mul
        from simulator.local import ZERO

        a, b = (F(2, 3), F(1, 4)), (F(-3, 7), F(5, 2))
        joint = loop.connected_link(a, b)
        self.assertEqual(joint, [[ZERO, mul(a, conj(b))], [mul(b, conj(a)), ZERO]])
        self.assertEqual(loop.connected_link(a, ZERO), [[ZERO, ZERO], [ZERO, ZERO]])
        flipped = loop.connected_link(a, (-b[0], -b[1]))
        self.assertEqual(add(joint[0][1], flipped[0][1]), ZERO)
        for phase in (-1, 0, 1):
            finite = loop.link_generator(phase, connected=True)
            bare = loop.link_generator(phase)
            for i in range(3):
                self.assertEqual(finite[i][i], ZERO)
                self.assertEqual(
                    (finite[i][(i + 1) % 3], finite[i][(i - 1) % 3]),
                    (bare[i][(i + 1) % 3], bare[i][(i - 1) % 3]),
                )
        self.assertEqual(
            loop.open_chain_generator(connected=True), [[0, 1, 0], [1, 0, 1], [0, 1, 0]]
        )

    def test_open_photonic_crystal_holds_out_all_three_resonances(self):
        from foundations.finite_math.matrix_membrane import spectrum
        from simulator import evidence

        controls, observed = spectrum.data()
        self.assertEqual(controls, (F(".879"), F(".928")))
        peaks = tuple(F(row["measured"]) for row in observed)
        self.assertEqual(
            spectrum.degree_weight_bounds(controls, peaks), (F(-1, 8), F(1, 24))
        )
        self.assertEqual(spectrum.affine_floor(peaks), F(1, 200))
        bare = evidence.open_cavity_spectrum(1)
        (baseline,) = evidence.evaluate(case="open-cavity-spectrum")
        self.assertEqual(bare["status"], "GAP")
        self.assertEqual(bare["standard"]["status"], "PASS")
        self.assertEqual(baseline["status"], "PASS")
        self.assertEqual(
            [p["hajduch"] for p in bare["comparison"]["points"]],
            [0.879, 0.9035, 0.9525],
        )
        for point in baseline["comparison"]["points"]:
            self.assertIsNone(point["observed_se"])
            self.assertLess(abs(point["hajduch_minus_observed"]), 0.00051)
            self.assertLess(abs(point["hajduch_minus_standard"]), 1e-12)

    def test_two_equal_links_on_an_open_chain_have_a_discriminating_readout(self):
        from foundations.finite_math.matrix_membrane import loop
        from simulator.energy_path import propagate

        gram = loop.open_chain_generator()
        self.assertEqual(gram, [[1, 1, 0], [1, 2, 1], [0, 1, 1]])
        # At Jt/h = 1/6 the detuned bright-state pair reaches its first maximum.
        initial = ([0, 1, 0], [0, 0, 0])
        state = propagate(
            initial,
            F(1, 6),
            1,
            diagonal=[gram[i][i] for i in range(3)],
            bonds=[gram[0][1], gram[1][2]],
        )
        self.assertLessEqual(
            abs(state.probability(1) - F(1, 9)), state.observable_error
        )
        bare = propagate(initial, F(1, 6), 1, diagonal=[0, 0, 0], bonds=[1, 1])
        self.assertLess(bare.probability(1) + bare.observable_error, F(1, 90))

    def test_resolved_links_reproduce_the_measured_loop_direction(self):
        from foundations.finite_math.matrix_membrane import loop
        from simulator import standard
        from simulator.evidence import triangle_circulation

        for phase in (-1, 0, 1):
            gram = loop.link_generator(phase)
            self.assertEqual([gram[i][i] for i in range(3)], [(2, 0)] * 3)
            self.assertEqual(gram[0][2], (1, 0) if phase == 0 else (0, phase))
            for t in (100, 200):
                value, bound = loop.readout(t, phase)
                self.assertLess(bound, F(1, 10**12))
                self.assertAlmostEqual(
                    float(value), standard.triangle_contrast(t, phase), places=12
                )
        sourced = triangle_circulation(loop.readout)
        erased = triangle_circulation(lambda t, phase: loop.readout(t, 0))
        self.assertEqual(sourced["metrics"]["directions_correct"], 4)
        self.assertEqual(sourced["status"], "PASS")
        self.assertEqual(erased["metrics"]["directions_correct"], 0)
        self.assertEqual(erased["status"], "GAP")

    def test_commutator_potential_in_a_measured_exchange_doublet(self):
        from foundations.finite_math.matrix_membrane import doublet
        from simulator.evidence import swap_revival

        for a, b in [
            ([[0, 1], [1, 0]], [[1, 0], [0, -1]]),
            ([[2, 3], [3, 5]], [[-1, 4], [4, 2]]),
        ]:
            square = doublet.square(a, b)
            self.assertEqual(square, [[square[0][0], 0], [0, square[0][0]]])
        self.assertEqual(doublet.auxiliary_square(), [[1, 1, 0], [1, 1, 0], [0, 0, 2]])
        bare, extended = doublet.compare()
        self.assertEqual(len(bare["comparison"]["points"]), 25)
        self.assertEqual(bare["status"], "GAP")
        self.assertEqual(extended, swap_revival())
        self.assertEqual(extended["status"], "PASS")

    def test_closed_dipoles_and_first_half_amplitude_event(self):
        for n in (2, 3, 4, 8):
            self.assertTrue(membrane.dipoles_close(n))
        coarse = membrane.half_event_bounds(64)
        fine = membrane.half_event_bounds(1024)
        self.assertLess(coarse[0], fine[0])
        self.assertLess(fine[1], coarse[1])
        self.assertLess(fine[1] - fine[0], F(1, 2000))
        self.assertTrue(1 < fine[0] < fine[1] < F(3, 2))
        # Doubling the starting amplitude or quadrupling the coupling halves the time.
        self.assertEqual(
            membrane.half_event_bounds(1024, 2, 1), tuple(x / 2 for x in fine)
        )
        self.assertEqual(
            membrane.half_event_bounds(1024, 1, 4), tuple(x / 2 for x in fine)
        )

    def test_spin_sums_against_closed_rank_law(self):
        for n in range(2, 34):
            with self.subTest(n=n):
                coeff = membrane.spin_sums(n)
                self.assertEqual(coeff, membrane.coefficients(n))
                self.assertEqual(coeff.fourth, F(1, 5) - F(4, 15 * (n * n - 1)))
                self.assertEqual(coeff.interaction, F(4, 15) - F(4, 5 * (n * n - 1)))
        self.assertEqual(membrane.spin_sums(2).quadrupole_mass, 0)
        self.assertEqual(membrane.spin_sums(2).interaction, 0)

    def test_threshold_is_sharp_for_every_larger_rank(self):
        for tolerance in [F(1, 2), F(1, 99), F(1, 1000), F(1, 10**12), F(1, 10**50)]:
            n = membrane.sufficient_rank(tolerance)
            error = lambda k: F(4, 15) - membrane.coefficients(k).interaction
            self.assertLessEqual(error(n), tolerance)
            self.assertLess(error(n + 1), error(n))
            if n > 2:
                self.assertGreater(error(n - 1), tolerance)
        self.assertEqual(membrane.sufficient_rank(F(1, 1000)), 29)
        self.assertEqual(membrane.sufficient_rank(F(4, 5 * (29**2 - 1))), 29)

    def test_reciprocity_both_projections_and_omitted_mode(self):
        for n in (2, 3, 4, 7, 10):
            coeff = membrane.coefficients(n)
            matrix = membrane.direct_forces(n)
            self.assertEqual(matrix.interaction, coeff.interaction)
            self.assertEqual(matrix.force_a, coeff.interaction)
            self.assertEqual(matrix.force_b, coeff.interaction)
            self.assertEqual(matrix.leak_squared, 3 * coeff.quadrupole_mass)
            if n > 2:
                self.assertEqual(coeff.interaction / coeff.quadrupole_mass, 3)
                self.assertEqual(
                    coeff.interaction / coeff.dipole_mass,
                    F(4, 5) * (1 - F(3, n * n - 1)),
                )
                self.assertGreater(matrix.leak_squared, 0)
        self.assertEqual(membrane.bracket_energy([[1, 0], [0, 4]], [[2, 0], [0, 5]]), 0)
