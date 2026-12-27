"""An internal size reading must be made from its own two streams."""
import unittest
import numpy as np
from . import extent as e


class Size(unittest.TestCase):
    def test_record_all_rechecks(self):
        state = e.restore(4, 1, "live")
        row = e.formed(4, 1, "live", e.ring.measure(state))
        self.assertEqual(list(row["challenges"]), ["0", "1", "2", "3"])
        self.assertFalse(row["flags"])

    def test_partial(self):
        g = np.array([[[True, True], [True, False], [True, True], [True, False]]])
        tag = np.array([[0, 0, 1, 0]])
        self.assertEqual(e.local(g, tag, 8)["size"].tolist(), [[2]*4])
        self.assertFalse(np.all(e.local(g, tag, 8, True)["size"] == 2))

    def test_rotating(self):
        for n in range(3, 8):
            row = e.rotating(n)
            self.assertFalse(row["flags"])
            self.assertLess(row["first_one"], row["correct"])
            self.assertEqual(row["first_all"], 0)

    def test_identical(self):
        g = np.ones((1, 8, 2), dtype=bool)
        tag = np.zeros((1, 8), dtype=np.int64)
        self.assertTrue(np.all(e.local(g, tag, 32)["size"] == 1))
        tag[0, 0] = 1
        self.assertTrue(np.all(e.local(g, tag, 32)["size"] == 8))
