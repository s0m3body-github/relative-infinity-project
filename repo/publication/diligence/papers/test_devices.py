import unittest

from . import devices


class Survey(unittest.TestCase):
    def test_conflict_requires_a_fixed_label(self):
        for steps in (128, 256):
            row = devices.survey(steps)
            self.assertEqual(row["pairs"], 496)
            self.assertEqual(row["different_cuts"], 1280)
            self.assertLess(row["first_max"], 0.16172)
            self.assertLess(row["survey4"], 0.19374)
            self.assertEqual(row["answers"], ["11", "01", "00"])
            self.assertEqual(row["covered"], 496)


if __name__ == "__main__":
    unittest.main()
