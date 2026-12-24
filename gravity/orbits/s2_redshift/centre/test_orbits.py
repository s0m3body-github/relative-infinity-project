import unittest
from . import orbits as o


class OrbitCollection(unittest.TestCase):
    def test_exact_grid(self):
        for study, design in o.DESIGN.items():
            self.assertLessEqual(sum(design.values()) + len(design) + 1, 512)
            with self.assertRaises(ValueError):
                o.combine(study, [])
        with self.assertRaises(ValueError):
            o.reduce_panel("exp", "primary", [])

    def test_pairs(self):
        self.assertEqual(o.model("omitted"), ("exp", "omitted"))
        self.assertEqual(o.model("gr"), ("gr", "full"))
        self.assertEqual(o.DESIGN["exp"], o.DESIGN["gr"])
