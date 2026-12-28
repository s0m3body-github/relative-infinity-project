"""A causal stencil and the order defect of an in-place sweep."""
import unittest
from .stencil import cone, overwritten


class Stencil(unittest.TestCase):
    def test_graph(self):
        for v in (-.6, .6):
            row = cone(8, v, 1, .4, .25, 4)
            self.assertLess(row["error"], 1e-12)
            self.assertGreater(row["all"]["extensions"], 1)
            self.assertEqual(row["events"], 16)
            self.assertNotEqual(row["schedules"][0], row["schedules"][-1])

    def test_future_cone(self):
        for u in (1, .9):
            c = overwritten(8, u)
            self.assertEqual(c["safe"], [0, 0])
            self.assertGreater(c["forward"][1], 0)
            self.assertEqual(c["forward"][0], 0)
            self.assertEqual(c["forward"][1], c["backward"][0])
            self.assertEqual(c["backward"][1], 0)
