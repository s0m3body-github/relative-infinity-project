"""Use the old and new event catalogs without applying a pulse to an untimed event."""

import unittest
from . import g_forecast as p


class Frozen(unittest.TestCase):
    def test_matched(self):
        mix = p.rec.frozen()
        self.assertEqual(
            len(p.events(mix)),
            len(
                {(i, p.width(name, i)) for name, t in mix.items() for i, w in t["mix"]}
            ),
        )
        self.assertEqual(p.width(p.rec.COMMON, 19000), 0.0)
        self.assertIn(0.25, {w for i, w in p.events(mix)})
        self.assertEqual(p.expected("H", p.rec.COMMON, mix)["merged"], 64)
        self.assertEqual(p.expected("H", "full/0.0/merged/1718", mix)["merged"], 63)
