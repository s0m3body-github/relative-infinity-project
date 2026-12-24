"""Frozen trials and complete-atom identity checks."""

import unittest
import numpy as np
from . import radial_detector as r


class Trial(unittest.TestCase):
    def test_protocol(self):
        t = r.freeze()
        self.assertEqual(len(t["mix"]), 52)
        self.assertEqual(t["level"], 1.25)
        self.assertAlmostEqual(sum(x for _, x in t["mix"]), 1.0, places=14)
        self.assertTrue(all(x > 0 for _, x in t["mix"]))

    def test_controls(self):
        self.assertAlmostEqual(r.old("H", 4)["prediction"][61], 0.472052, places=5)
        self.assertLess(r.old("H", 0)["prediction"][61], 0.464)
        with self.assertRaises(ValueError):
            r.old("A", 7)
        self.assertEqual(len(r.rows()), 106)
        self.assertEqual(r.rows()[61]["observed"], 0.422)
        self.assertEqual(r.rows()[61]["reference"], 0.408)
        self.assertEqual(r.rows()[15]["angle"], 20)

    def test_paths(self):
        for key in "AH":
            for size in (0, 4):
                path = r.path(key, size, 54.4, 6)
                self.assertTrue(path.is_file())
        with self.assertRaises(ValueError):
            r.assemble("A", 6)
        with self.assertRaises(ValueError):
            r.assemble("H", 4, [13])
