import unittest
import numpy as np
from .exchange import contrast, invert, structured


class Exchange(unittest.TestCase):
    def test_tail_inversion(self):
        # All three nontrivial assignments yield the same slope.
        self.assertEqual(invert(10., np.array([4., 7., 8.]), np.array([3., 1.5, 1.]), .5),
                         (0.5, [2., 2.]))
        # With one hundred draws one exact repeat contributes to both tails.
        p, limits = invert(-4., np.r_[-4., np.zeros(99)], np.r_[0., 2*np.ones(99)])
        self.assertEqual(p, 4/101)
        self.assertEqual(limits, [-2., -2.])
        self.assertIsNone(invert(0., np.zeros(10), np.zeros(10))[1])

    def test_group_offset_and_reverse(self):
        sample = [(i//10, (i%10, (i%10)*3+100*(i//10))) for i in range(20)]
        pos = contrast(sample, 8, 1000)
        neg = contrast([(k, (-x, y)) for k, (x, y) in sample], 8, 1000)
        self.assertEqual(pos["slope8"], 24.)
        self.assertEqual(neg["slope8"], -24.)
        self.assertTrue(np.allclose(pos["interval8"], [24, 24]))
        self.assertEqual(pos["p"], neg["p"])
        self.assertIsNone(contrast([(0, (1, 2)), (1, (4, 9))], 5, 100)["slope8"])

    def test_membership(self):
        rows = structured("second", "T3", "full", "shift", -1)
        self.assertTrue(rows)
        self.assertTrue(all(len(k) == 4 for k, _ in rows))
        self.assertTrue(all(len(k[-1]) == 2 for k, _ in rows))
        self.assertLessEqual(len(rows), 232)
