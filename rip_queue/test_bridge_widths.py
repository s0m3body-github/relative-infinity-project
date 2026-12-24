"""Cannot infer a duration effect by comparing two different distributions."""

import unittest
from . import bridge_widths as w


class Widths(unittest.TestCase):
    def test_matched(self):
        cases = w.cases()
        self.assertEqual(len(cases), 12)
        for size in (0.02, 0.05, 0.25):
            z = [cases[f"{size}/{x}"] for x in (0.0, 0.02, 0.05, 0.25)]
            self.assertTrue(all(u["mix"] == z[0]["mix"] for u in z))
            self.assertTrue(all(u["level"] == z[0]["level"] for u in z))
