"""Identity and partition checks for the matched radial replay."""

import unittest
from . import radial_wave as w


class TestWave(unittest.TestCase):
    def test_targets(self):
        for key, counts in [("A", (10, 11, 8, 7)), ("H", (13, 14, 11, 7))]:
            for size in (0, 1, 4, 6, 7):
                self.assertEqual(
                    w.config(key, size).counts, counts + ((size,) if size else ())
                )
        for bad in [("B", 4), ("A", -1)]:
            with self.assertRaises(ValueError):
                w.config(*bad)

    def test_tasks(self):
        jobs = w.tasks(["H-7-c-pivot", "A-7-c-rest", "A-7-c-pivot"])
        self.assertEqual(len(jobs), 116)
        self.assertEqual({j for k, g, e, j in jobs if k == "A"}, set(range(113)))
        self.assertEqual({j for k, g, e, j in jobs if k == "H"}, {5, 6, 7})
        self.assertEqual(w.tasks(["H-4-b-6"]), [("H", 4, 54.3944, 6)])
        for spec in (["H-4-a-5", "H-4-a-pivot"], ["H-7-a-113"], ["H-4-d-1"]):
            with self.assertRaises(ValueError):
                w.tasks(spec)

    def test_path(self):
        self.assertNotEqual(w.name("A", 7, 54.3943, 6), w.name("A", 7, 54.3944, 6))
