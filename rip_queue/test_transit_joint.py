"""Separate observed low-energy failures from hypothetical beam requirements."""

import unittest
from . import transit_joint as j


class Joint(unittest.TestCase):
    def test_orders(self):
        for mode, size in zip(
            ("nominal", "ten", "all", "fresh", "both"),
            (314, 442, 570, 698, 826),
            strict=True,
        ):
            for e, inc in [("16.5", 60), ("30", 24), ("both", 84)]:
                cols, pick = j.selection(mode, e)
                self.assertEqual(len(cols), size + inc)
                self.assertEqual(len(set(pick)), len(pick))
                self.assertEqual(len(set(v[:3] for v in cols)), size + inc)
                if mode == "nominal":
                    self.assertFalse(
                        any(c[0] in (0.01, 0.025, 54.3943, 54.3944) for c in cols)
                    )
