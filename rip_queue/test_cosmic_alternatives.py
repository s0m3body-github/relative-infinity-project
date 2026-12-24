import unittest
from .cosmic_alternatives import calibrated_inputs, initial_excess


class CosmicAlternatives(unittest.TestCase):
    def test_equal_and_opposite_correlated_input_controls_share_the_quiet_field(self):
        import numpy as np

        for scale in ("high", "red"):
            middle = calibrated_inputs(scale, 0)[0][1]
            for i in range(1, 9):
                (minus, a), (plus, b) = calibrated_inputs(scale, i)
                self.assertEqual(minus[:-2], plus[:-2])
                for name in middle:
                    self.assertAlmostEqual(
                        (a[name] + b[name]) / 2, middle[name], places=10
                    )
            self.assertLess(calibrated_inputs(scale, 2)[1][1]["hrd"], middle["hrd"])
        np.testing.assert_allclose(
            [initial_excess(k) for k in (1, 2, 3)], [0.025, 0.05, 0.075]
        )
