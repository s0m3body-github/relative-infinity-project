import unittest

from . import design as d


class DesignTest(unittest.TestCase):
    def test_assignments(self):
        self.assertEqual(len(set(d.PROFILES)), 4)
        for times in d.PROFILES:
            self.assertEqual(sum(times), 3120)
            self.assertEqual(times[0]+times[1], 1000)
            self.assertTrue(all(b > a for a, b in zip(times, times[1:])))

    def test_capacities(self):
        for size, limit in enumerate((.5, .75, .875, 1.), 1):
            self.assertEqual(d.best(size)["score"], limit)
            self.assertEqual(d.codebook(size), limit)
        self.assertEqual(d.best(2, (3, 3, 1, 1))["score"], .875)
        self.assertEqual(d.best(2, (1, 0, 0, 0))["score"], 1.)

    def test_adverse(self):
        self.assertEqual(d.best(2, leak=True)["score"], 1.)
        self.assertEqual(d.score(360, 0, 0), 0)
        self.assertEqual(d.score(None, 0, 1), 0)
        self.assertEqual(d.score(280, 0, 0), 1)
        self.assertEqual(d.jitter(0)["correct"], True)
        self.assertFalse(d.jitter(80)["correct"])

    def test_tail(self):
        gate = d.gate(128)
        self.assertLessEqual(gate["tail"], .01)
        self.assertGreater(gate["one_less"], .01)
