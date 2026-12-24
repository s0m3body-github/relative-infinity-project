"""Interior amplitudes move with the sample, leg averages move with the radius."""

import unittest
from . import coherence_recheck as r


class Recheck(unittest.TestCase):
    def test_scale(self):
        a, b = r.rescale(
            [
                (4, 120, 0.1, 0.2, 0.3, -1.0, "pair"),
                (2, 118, 0.2, 0.1, 0.0, None, "pair"),
            ],
            0.9,
        )
        self.assertEqual(a[-2:], (-0.9, "pair"))
        self.assertEqual(b[-2:], (None, 0.9))

    def test_survivor(self):
        self.assertEqual(
            r.best({"ten": {"weights": [1]}, "both": {"maximum": -0.001}}), "ten"
        )
        self.assertIsNone(r.best({"nominal": {"maximum": -0.01}}))
