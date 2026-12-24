import unittest
from . import g_seventh as g


class Forecast(unittest.TestCase):
    def test_locked(self):
        t = g.frozen()[g.NAME]
        self.assertAlmostEqual(sum(v for i, v in t["mix"]), 1, 10)
        self.assertTrue(all(v > 0 for i, v in t["mix"]))
        self.assertEqual(len(t["mix"]), 50)
        self.assertEqual(t["level"], 1.25)
        self.assertTrue(all(g.p.width(g.NAME, i) == 0 for i, v in t["mix"]))
