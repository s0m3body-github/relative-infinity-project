"""Numerical checks and measured regressions for the controller's energy record."""

import unittest
from dataclasses import replace
from math import sqrt

from quantum.energy_exchange.drive_energy import finite, reference
from quantum.energy_exchange.drive_energy.apparatus import CAL, readout


class PulseEnergyTests(unittest.TestCase):
    def test_field_and_bath_account_for_qubit_energy(self):
        for x in (0, 0.5, 2, 5.7):
            rho, z, bath = finite.propagate(x)
            self.assertAlmostEqual(rho[0] + rho[2], 1, places=10)
            self.assertAlmostEqual(
                z[0] + z[2] + rho[2] - CAL.initial_excited, bath, places=9
            )

    def test_count_and_selection_are_distinct(self):
        # Perfect energy measurement gives two exhaustive outcomes. Their
        # probability-weighted conditional means must give the unconditioned mean.
        ideal = replace(CAL, ground_fidelity=1.0, excited_fidelity=1.0)
        rho, z, _ = finite.propagate(4.4, apparatus=ideal)
        avg, g, e = readout(rho, z, ideal)
        self.assertAlmostEqual(avg, g * rho[0] + e * rho[2], places=10)
        self.assertLess(g, -1)
        self.assertGreater(e, 1)
        self.assertLess(abs(avg), 1)

    def test_vacuum_emission_fixes_the_sign_and_rate(self):
        isolated = replace(
            CAL,
            relaxation_rate=CAL.line_rate,
            bath_excited=0,
            initial_excited=1.0,
            dephasing_rate=0.0,
        )
        from math import exp

        exact = 1 - exp(-CAL.line_rate * CAL.pulse_us)
        self.assertAlmostEqual(
            reference.predict(0, apparatus=isolated)[0], exact, places=11
        )
        self.assertLess(abs(finite.predict(0, apparatus=isolated)[0] - exact), 2e-6)

    def test_a_bin_preserves_trace_and_counts_single_excitations(self):
        from math import sin

        t, m = finite.bin_maps(0, 0.1)
        for state in ((1, 0, 0), (0, 0, 1), (0.5, 0.5, 0.5)):
            g, _, e = finite.apply(t, state)
            delta, _, extra = finite.apply(m, state)
            self.assertAlmostEqual(g + e, 1)
            self.assertAlmostEqual(delta + extra, state[2] * sin(sqrt(0.1)) ** 2)

    def test_independent_field_reference_under_refinement(self):
        for x in (0.4, 1.84, 4.19, 5.72):
            f = finite.predict(x, 1024)
            s = reference.predict(x, 1024)
            self.assertLess(max(abs(a - b) for a, b in zip(f, s)), 0.002)
