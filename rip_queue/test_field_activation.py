import unittest
import numpy as np
from .field_activation import activation, allowed_share, training_loss


class FieldActivation(unittest.TestCase):
    def test_partial_wave_gates_select_complete_sectors_at_the_physical_beam(self):
        from .field_activation import sector_masks, splice

        masks = sector_masks(30.0)
        self.assertEqual(masks["J<=4"], set(range(5)))
        self.assertEqual(masks["J>4"], set(range(5, 113)))
        for j in (2, 3, 4):
            self.assertEqual(masks[f"J={j}"], {j})
            self.assertEqual(masks[f"all except J={j}"], set(range(113)) - {j})
        self.assertEqual(masks["J=2..4"], {2, 3, 4})
        self.assertLess(len(masks["b<6"]), len(sector_masks(100.0)["b<6"]))
        off = dict(partials={"30.0": {"0": "a", "1": "b"}})
        on = dict(partials={"30.0": {"0": "A", "1": "B"}})
        self.assertEqual(
            splice(off, on, 30.0, {1})["partials"]["30.0"], {"0": "a", "1": "B"}
        )
        self.assertEqual(off["partials"]["30.0"]["1"], "b")

    def test_powers_share_threshold_and_training_anchor(self):
        for power in (1, 2, 4):
            self.assertEqual(activation(10.2, power), 0)
            self.assertEqual(activation(100, power), 1)
            self.assertEqual(activation(200, power), 1)
        self.assertAlmostEqual(activation(55.1, 2), 0.25)

    def test_band_intersection_includes_decreasing_and_constant_counts(self):
        rows = [10, 20, 30]
        result = allowed_share(rows, [1, 2, 3], [3, 0, 3], [1.2, 1, 2], [2.4, 1.6, 4])
        np.testing.assert_allclose(result["allowed"], [0.2, 0.5])
        self.assertEqual(result["lower_angle"], 20)
        self.assertEqual(result["upper_angle"], 20)
        self.assertIsNone(allowed_share([36], [1], [1], [2], [3])["allowed"])
        self.assertIsNone(allowed_share([36], [0], [1], [2], [3])["allowed"])

    def test_original_objective_uses_separate_sides(self):
        self.assertAlmostEqual(
            training_loss(
                np.array([2.0, 4.0]),
                np.array([3.0, 3.0]),
                np.array([2.5, 2.0]),
                np.array([5.0, 5.0]),
            ),
            4.25,
        )
