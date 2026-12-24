import unittest

import numpy as np
from . import overlap as o


class Pair(unittest.TestCase):
    def test_one_predecessor_and_cone(self):
        # The point (.25,.75) can receive only A at separation .5.
        x, _ = o.field(np.array([[.25, .75]]), 4, .5, 2, 80)
        t = 1 - o.MODES**2 / 16
        for trace in x:
            np.testing.assert_allclose(trace[0, 0], t)
            np.testing.assert_array_equal(trace[0, 1], 1.)
        empty, _ = o.field(np.empty((0, 2)), 4, .5, 2, 80)
        np.testing.assert_array_equal(empty[:, :, :2], 1.)

    def test_shared_marks(self):
        p = np.random.default_rng(815).random((140, 2))
        for d in (0., .125, .5):
            x, work = o.field(p, 128, d, 4, 111)
            self.assertLessEqual(work["max_retained"], 16)
            np.testing.assert_allclose(x[:3, :, 0] - x[:3, :, 1], x[:3, :, 2], atol=2.e-13)
            for y in (-2., .9, 3.):
                moved, check = o.field(p, 128, d, 4, 111, rapidity=y)
                np.testing.assert_allclose(moved, x, atol=1.e-13)
                self.assertEqual(check, work)
            if d == 0:
                np.testing.assert_array_equal(x[:, :, 2], 0.)
            else:
                self.assertGreater(np.max(abs(x[3, :, 2] - x[3, :, 0] + x[3, :, 1])), .001)
        with self.assertRaises(ValueError):
            o.reduce([])

    def test_detector_order(self):
        a = np.array([1., -1.])
        self.assertEqual(o.readouts(a)["coherent"], 0.)
        self.assertEqual(o.readouts(a)["power"], 1.)
        for d in o.OFFSETS:
            p = o.reference(d/16)
            np.testing.assert_allclose(p[1:, 0].mean(axis=0), p[1:, 1].mean(axis=0), atol=1.e-14)
