from fractions import Fraction as F
import unittest

from .contacts import H
from .use import task, menu, select, crossings, original


class Consequence(unittest.TestCase):
    def test_silence(self):
        for p in (H, F(1, 8)):
            for w in (F(0), F(1)):
                for trusted in (False, True):
                    z = task((5, 4), 3, p, True, trusted, w)
                    self.assertEqual(z["learn"][0], z["prior"][0])
                    self.assertEqual(z["known"], z["prior"][0])

    def test_boundary(self):
        for p, cut in ((H, F(7969, 13345)), (F(1, 8), F(73431, 93415))):
            context = (5, 4), 3, p, True, True
            self.assertIn(cut, crossings(*context))
            z = task(*context, cut)
            self.assertGreater(z["learn"][0], z["prior"][0])
            self.assertLessEqual(z["redraw"], z["prior"][0])
            self.assertEqual(select(menu(*context), 1-cut, cut)[3], 0)
        self.assertTrue(original())

    def test_no_energy(self):
        z = task((1, 1), 1, H, True, False, H)
        self.assertEqual(z["learn"][0], 0)
