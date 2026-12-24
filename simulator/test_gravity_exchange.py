"""Cross-sector checks on a compact closed doublet and a neutron above a mirror."""

from fractions import Fraction as Q
from unittest import TestCase
from unittest.mock import patch

from gravity.mutual_fall.hajduch_mutual_fall import Pair
from gravity.quantum_exchange import bridge
from gravity.quantum_exchange.analyse import pi_speeds
from simulator import evidence, standard
from simulator.local import ONE, ZERO, exchange


class GravityExchangeTests(TestCase):
    def test_total_source_is_constant_during_resonant_transfer(self):
        state = [ONE, ZERO]
        for cycles in (0, Q(1, 8), Q(1, 7), Q(1, 2)):
            exchange(state, 0, 1, cycles)
            energy = bridge.doublet_energy(state, 1, 13_000_000)
            self.assertEqual(energy, 1)
            self.assertEqual(bridge.source_mass(energy), 1 / Q(bridge.C**2))
            self.assertEqual(bridge.inertial_mass(energy), bridge.source_mass(energy))

    def test_dressed_energy_changes_field_and_transport_by_the_same_amount(self):
        # Common phase (1+i)/sqrt(2) gives rational components for both eigenvectors.
        half = (Q(1, 2), Q(1, 2))
        rates = 13_000_000
        gap = 2 * bridge.H * rates  # n=4 exactly
        energies = [
            bridge.doublet_energy([half, (sign * half[0], sign * half[1])], 1, rates, 4)
            for sign in (-1, 1)
        ]
        low, high = energies
        self.assertEqual(high - low, gap)
        mass_change = bridge.source_mass(high) - bridge.source_mass(low)
        self.assertEqual(mass_change, gap / bridge.C**2)
        gravity = Q("6.67430e-11")
        separ = 10
        fields = [
            Pair(bridge.source_mass(e), 1, 1, 1, gravity).field_energy(separ)[0][1]
            for e in energies
        ]
        self.assertEqual(fields[1] - fields[0], gravity * mass_change / separ)
        works = [
            bridge.stationary_energy(e, 9) - bridge.stationary_energy(e, 2)
            for e in energies
        ]
        self.assertEqual(works[1] - works[0], 7 * mass_change)

    def test_finite_neutron_bounds_and_grid_refinement(self):
        for i, j in ((1, 3), (1, 4), (2, 4), (2, 5)):
            reference = standard.neutron_transition_hz(
                i, j, bridge.PF2_G, bridge.NEUTRON_KG, bridge.H
            )
            coarse = bridge.frequency_bounds(i, j, cells_per_length=32)
            fine = bridge.frequency_bounds(i, j, cells_per_length=64)
            self.assertLess(fine[1] - fine[0], Q(3, 10**6))
            self.assertLess(max(abs(float(x) - reference) for x in fine), 0.028)
            self.assertLess(
                reference - float(fine[0]), (reference - float(coarse[1])) / 3
            )
        # An exact grid eigenvalue at a bisection endpoint (one interior site).
        lo, hi = bridge.level_bounds(1, 1, 2)
        self.assertLessEqual(lo, 3)
        self.assertGreaterEqual(hi, 3)

    def test_measured_first_flip_lies_in_ray_velocity_range(self):
        lower, upper = pi_speeds()
        self.assertLess(lower, 2.1)
        self.assertGreater(upper, 2.1)

    def test_2021_mesh_error_is_small_against_the_measured_residual(self):
        lo, hi = bridge.frequency_bounds(1, 6, bridge.CORNER_CUBE_G, 128)
        ref = standard.neutron_transition_hz(
            1, 6, bridge.CORNER_CUBE_G, bridge.NEUTRON_KG, bridge.H
        )
        self.assertLess(hi - lo, Q(3, 10**6))
        self.assertLess(max(abs(float(x) - ref) for x in (lo, hi)), 0.0113)

    def test_the_two_observables_detect_different_changes(self):
        with patch.object(bridge, "source_mass", return_value=2 * bridge.NEUTRON_KG):
            r = evidence.neutron_spectrum("2012")
            self.assertEqual(r["status"], "GAP")
            self.assertEqual(r["standard"]["status"], "PASS")
            self.assertEqual(evidence.capture_mass_energy()["status"], "PASS")
        with patch.object(
            bridge, "inertial_mass", return_value=Q(999, 1000) / bridge.C**2
        ):
            r = evidence.capture_mass_energy()
            self.assertEqual(r["status"], "GAP")
            self.assertEqual(r["standard"]["status"], "PASS")
