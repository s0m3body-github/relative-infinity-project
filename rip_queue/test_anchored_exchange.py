import unittest
from unittest.mock import patch

import numpy as np

from . import anchored_exchange as exchange
from .matrix_search import couplings
from .shape_beams import start_point


class AnchoredExchange(unittest.TestCase):
    def test_power_search_preserves_both_anchors_and_logarithmic_limit(self):
        powers = np.array([-1.0, -0.5, -1e-10, 0.0, 1e-10, 0.5, 1.0, 2.5])
        np.testing.assert_array_equal(
            exchange.power_fraction(powers, 100), np.zeros_like(powers)
        )
        np.testing.assert_array_equal(
            exchange.power_fraction(powers, 50), np.ones_like(powers)
        )
        low = exchange.power_fraction(powers, 16.5)
        np.testing.assert_allclose(low[2:5], np.log(0.165) / np.log(0.5), atol=1e-8)
        for i, law in ((1, "inverse-speed"), (5, "speed"), (6, "energy")):
            self.assertAlmostEqual(low[i], exchange.fraction(law, 16.5))

    def test_same_calibration_and_common_fifty_scale(self):
        baseline = start_point("calibration", "constant")
        delta = np.arange(11, dtype=float) / 8
        at_low = []
        for law in exchange.LAWS:
            for energy, expected in ((100, baseline), (50, baseline + delta)):
                p = exchange.coefficients(law, energy, delta)
                np.testing.assert_array_equal(p, expected)
                for j in (0, 1, 2):
                    k = couplings("spin-matrix", p[None], j)
                    np.testing.assert_array_equal(k, k.swapaxes(-1, -2))
                    if j == 0:
                        self.assertFalse(np.any(k[:, 0]))
            at_low.append(exchange.coefficients(law, 16.5, delta)[-1])
        self.assertEqual(len(set(at_low)), len(exchange.LAWS))

    def test_no_access_to_held_beam_during_search(self):
        row = dict(
            data=dict(observed=2, lower=1, upper=3),
            bars=2,
            angle=20,
            channel="two_p",
            panel="test",
            reference=3.5,
        )
        with patch.object(
            exchange, "packet", return_value={"rows": [row, dict(row, reference=5)]}
        ) as get:
            with patch.object(exchange, "Detector") as detector:
                detector.return_value.predict.return_value = np.array([[3.0]])
                train = exchange.Training(None, "speed")
                np.testing.assert_array_equal(
                    train.residual(np.zeros((1, 11))), [[0.5] * 6]
                )
                self.assertEqual(
                    {call.args[1] for call in get.call_args_list}, {16.5, 30, 50}
                )
                self.assertEqual(
                    {call.args[0] for call in get.call_args_list}, {"34", "36"}
                )
                self.assertTrue(
                    all(call.args[1] == [row] for call in detector.call_args_list)
                )
