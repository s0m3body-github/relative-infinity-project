"""Three specific observations added to an earlier panel."""

import unittest
from . import g_angles as g


class Row(unittest.TestCase):
    def test_select(self):
        names = [
            "atom-A4/0:upper",
            "atom-A4/46:lower",
            "atom-A4/65:upper",
            "atom-H4/65:upper",
            "atom-A4/105:upper",
            "atom-A/0:lower",
            "atom-A4/n3/0:upper",
        ]
        self.assertEqual(
            list(map(g.three, names)), [True, True, True, True, False, False, False]
        )
