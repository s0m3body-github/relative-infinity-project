import unittest
from types import SimpleNamespace
import numpy as np


class TargetResponse(unittest.TestCase):
    def test_equal_size_targets_and_ground_state_impulse_on_both_radial_meshes(self):
        from . import target_response as t
        from quantum.electron_current.collision_light import radial
        from quantum.electron_current.collision_light.response.projection import (
            populations,
        )

        self.assertEqual(t.COUNTS["angular"][:4], t.BASE)
        self.assertEqual(len(t.COUNTS["radial"]), len(t.BASE))
        for counts in t.COUNTS.values():
            self.assertEqual(sum(counts), 46)
        for step in (1, 2):
            grid = radial.mesh(120, step, 10)
            saved = []
            for counts in (t.BASE, t.COUNTS["radial"], t.COUNTS["angular"]):
                atom = radial.target(
                    grid, counts, 28, 1, bound_shell=3, bound_radius=40
                )
                saved.append(
                    [
                        sum(populations(grid, atom, t.kick(a)).values())
                        for a in (20, 100)
                    ]
                )
            np.testing.assert_allclose(
                saved,
                [[0.998764, 0.632551], [0.998764, 0.656685], [0.999981, 0.744599]],
                atol=2e-6,
            )

    def test_every_sector_once_and_positive_channels_have_separate_spin_flux(self):
        from . import target_response as t

        self.assertEqual([j for b in range(43) for j in t.sectors(b)], list(range(113)))
        raw = dict(
            channels=[(0, 0), (1, 0), (2, 1)],
            S=np.array([[-1 + 0j, 1j, 0], [-1 + 0j, 1, 0]]),
            born=np.array([0j, 0.1j, 0j]),
            iterations=[12, 11],
        )
        target = [SimpleNamespace(energy=v) for v in (-0.5, -0.125, 3)]
        data = t.outgoing(raw, target, [0, 1], 1.5)
        self.assertEqual(len(data["open"]), 2)
        self.assertEqual(data["flux_defect"], [0, 0])
        self.assertEqual(data["columns"][1][2:4], [[0, 1], [1, 0]])
        raw["S"][0, 1] = 0.9
        with self.assertRaises(ArithmeticError):
            t.outgoing(raw, target, [0, 1], 1.5)
