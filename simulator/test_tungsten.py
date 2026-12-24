"""Invariants of the moved-source phase and its independent force comparison."""

from dataclasses import replace
from functools import partial
from unittest import TestCase
from unittest.mock import patch

from gravity.quantum_exchange import bridge
from gravity.tungsten_phase import action, analyse, apparatus, newtonian


class MovedSourceTests(TestCase):
    def test_region_sum_and_differential_sign(self):
        base = apparatus.Setup()
        for solver in (action.phase, newtonian.phase):
            with self.subTest(solver=solver.__module__):
                run = partial(solver, panels=2)
                phase = run(base)
                self.assertGreater(phase, 0)
                self.assertAlmostEqual(
                    phase,
                    -run(replace(base, close=base.far, far=base.close)),
                    places=11,
                )
                self.assertEqual(run(replace(base, far=base.close)), 0)
                self.assertEqual(run(replace(base, cloud_separation=0)), 0)
                shift = 0.027
                moved = replace(
                    base,
                    apex_offset=shift,
                    close=tuple(z + shift for z in base.close),
                    far=tuple(z + shift for z in base.far),
                )
                self.assertAlmostEqual(run(moved), phase, places=10)
        self.assertAlmostEqual(sum(action.contributions()), action.phase(), places=13)

    def test_resolved_action_and_force_and_density_response(self):
        base = apparatus.Setup()
        varied = replace(base, center_mass_shift_kg=-0.0088)
        for setup in (base, varied):
            self.assertLess(abs(action.phase(setup) - newtonian.phase(setup)), 2e-8)
        self.assertLess(action.phase(varied), action.phase(base))
        self.assertLess(sum(analyse.truncation_bound(96, 96)), 7e-8)
        self.assertAlmostEqual(
            action.phase(gravity=2 * apparatus.G), 2 * action.phase()
        )

    def test_removing_mass_coupling_removes_only_finite_signal(self):
        with patch.object(bridge, "source_mass", return_value=0):
            self.assertEqual(action.phase(panels=2), 0)
            self.assertGreater(newtonian.phase(panels=2), 0)
