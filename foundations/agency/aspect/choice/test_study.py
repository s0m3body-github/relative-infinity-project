import unittest
import numpy as np
from . import study as s


class Choice(unittest.TestCase):
    def test_controller(self):
        for x, display in ((10, 87), (94, 24), (50, 80)):
            for a in (True, False):
                for gain in (0, .35, 1):
                    y = s.read(x, display, a, gain, "write")
                    self.assertAlmostEqual(y, s.read(x, display, a, gain, "read"))
                    self.assertEqual(y, s.read(x, display, a, gain, "write", True))
                    self.assertEqual(x, s.read(x, display, a, gain, "read", True))
                    if not a:
                        self.assertEqual(x, y)
        self.assertAlmostEqual(s.read(80, 20, True, .25, "write", True), 65)
        self.assertEqual(s.read(80, 20, True, .25, "read", True), 80)

    def test_direction(self):
        self.assertEqual(s.change(80, 30), 50)
        self.assertEqual(s.change(20, 70), 50)
        self.assertEqual(s.change(50, 30), 20)
        self.assertEqual(s.change(99, 100), -1)

    def test_trimming(self):
        for frac, pair in ((.5, (1, 5)), (.75, (2, 4)), (1., (3, 3))):
            np.testing.assert_allclose(s.tails([0, 3, 6], frac), pair)

    def test_transfer(self):
        self.assertEqual(s.gain(0, 40), 0)
        self.assertEqual(s.gain(12, 40), .3)
        self.assertEqual(s.gain(60, 40), 1)
        self.assertEqual(s.gain(-1, 40), 0)

    def test_sources(self):
        for name, n in zip(s.NAMES, (140, 232)):
            data = s.load(name)
            self.assertEqual(len(data), n)
            self.assertEqual({i["arm"] for i in data}, {0, 1})
