"""One common selection includes the bare column and every positive resolved strength."""

import unittest
import numpy as np
from . import transit_library as t


class Library(unittest.TestCase):
    def test_population(self):
        z = np.zeros(192)
        self.assertEqual(list(t.active(0, z)), [0])
        self.assertEqual(list(t.active(1, z)), [])
        z[:] = 1.0
        self.assertEqual(len(t.active(7, z)), 72)
        self.assertEqual(t.KEYS, ("coherent", "cell"))
        self.assertEqual(len(t.cols()), 910)
        self.assertEqual(len(t.ids(np.arange(11772))), 58860)
