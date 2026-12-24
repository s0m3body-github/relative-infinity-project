"""A pole of the assumed phase rule is distinct from a measured atomic level."""

import unittest
from . import two_pole as pole


class Geometry(unittest.TestCase):
    def test_phase_crossing(self):
        self.assertAlmostEqual(pole.energy(), 54.41987471422817)
        self.assertGreater(pole.energy(), 54.41)
        self.assertLess(pole.energy(), 54.425)
        self.assertEqual(pole.crossing(775, 18), (False, True))
        self.assertEqual(pole.crossing(337, 20), (False, True))
        self.assertEqual(pole.crossing(775, 42), (False, False))
        self.assertEqual(pole.crossing(775, 6), (False, False))

    def test_background_untouched(self):
        a = {1: dict(energy=54.425, start=object())}
        b = pole.fixed(a)
        self.assertEqual(a[1]["energy"], 54.425)
        self.assertEqual(b[1]["energy"], 54.4)
        self.assertIs(a[1]["start"], b[1]["start"])


class StoredExample(unittest.TestCase):
    def test_freezing_phases_partly_recovers_the_backward_ratio(self):
        import json

        t = json.loads((pole.tj.ROOT / "pole.json").read_bytes())
        self.assertEqual(t["remaining"], 24684)
        self.assertGreater(t["tests"]["nominal"]["interior_test"]["lower"], 0)
        self.assertNotIn("minimum_lower", t["tests"]["plus25"]["exact"])
        for n, count in (("34", 51), ("36", 49)):
            runs = t["targets"][n + "-0.025"]
            original = runs["[]"]
            fixed = runs["[52906, 42253]"]
            self.assertEqual(original["merged"], 39)
            self.assertEqual(fixed["merged"], count)
            self.assertLess(original["signed"][68], -1)
            self.assertLess(abs(fixed["signed"][68]), 1)
            self.assertGreater(fixed["signed"][15], 1)
