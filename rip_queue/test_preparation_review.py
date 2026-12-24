"""Small exact checks for the interpretation of repeated observations."""

from fractions import Fraction
import unittest
from . import paired_review as pairs, shadow_sensitivity as shadow


class PreparationTests(unittest.TestCase):
    def test_both_resolutions_required_and_one_draw_counted_once(self):
        def panel(a, b):
            windows = {i: True for i in range(6)}
            windows[0] = a
            record = dict(
                windows=windows,
                six=a,
                flight=dict(passes=b),
                clocks={"primary": dict(passes=True)},
            )
            return {"reference": record}

        self.assertEqual(
            pairs.failures(
                {"nominal": panel(True, True), "fine": panel(False, False)}, "reference"
            ),
            {0, "flight"},
        )

    def test_two_classes_with_equal_abundance_and_known_weight(self):
        classes = [(0, 2), (1, 2)]
        lo, hi = shadow.upper_weight(classes, 0, Fraction(4, 5))
        self.assertLessEqual(lo, 0.5)
        self.assertGreaterEqual(hi, 0.5)
        self.assertLess(hi - lo, 1e-7)
        self.assertIsNone(shadow.upper_weight(classes, -1, Fraction(1, 2)))
