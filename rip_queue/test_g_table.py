"""A stationary library is only valid for a complete atom with a known detector."""

import unittest
from . import g_table as g


class Table(unittest.TestCase):
    def test_names(self):
        tables = {g.key(k, v) for k in "AH" for v in ("base", "full")}
        self.assertEqual(len(tables), 4)
        self.assertFalse(any(k in g.off.p.NAMES for k in tables))
        for arg in [("A", "middle"), ("B", "full")]:
            with self.assertRaises(ValueError):
                g.key(*arg)
