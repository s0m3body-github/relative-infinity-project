import unittest

import numpy as np

from .swap_capacity import advance, elapsed, laws


class TransferClock(unittest.TestCase):
    def test_detuning_separates_population_and_current(self):
        x = np.array([-0.9, 0.0, 0.4, 2.0, 6.0, 18.0])
        for v in (0.0, 0.4, 1.0):
            for law in laws:
                np.testing.assert_allclose(
                    advance(elapsed(x, v, law, 0.75), v, law, 0.75), x, atol=2e-12
                )
                np.testing.assert_allclose(elapsed(x, v, law, 0), x)
        np.testing.assert_allclose(
            elapsed(x, 1, "population", 0.5), elapsed(x, 1, "current", 0.5)
        )
        np.testing.assert_allclose(
            elapsed(x, 0.4, "population", 0.5) - x,
            elapsed(x, 0.4, "current", 0.5) + elapsed(x, 0.4, "inphase", 0.5) - 2 * x,
        )
        self.assertGreater(
            np.max(
                abs(
                    elapsed(x, 0.4, "population", 0.5) - elapsed(x, 0.4, "current", 0.5)
                )
            ),
            0.1,
        )
