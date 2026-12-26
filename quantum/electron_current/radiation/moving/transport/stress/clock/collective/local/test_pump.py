"""Launch through the support while the fields start at rest."""
import unittest
from . import chain as m


class Load(unittest.TestCase):
    def test_normalization_after_release(self):
        for port in ("layer", "patch"):
            s = m.Chain("local", "free", 1, 8, 2)
            v = s.evolve(port, True)
            self.assertLess(v["defect"], 1e-8)
            self.assertGreater(v["force"], 0.)
            self.assertAlmostEqual(v["positive"]-v["returned"], m.ENERGY, places=12)
            self.assertTrue(0 < v["fraction"] < 1)
            self.assertEqual(len(v["field"]), 1025)
            self.assertLess(v["precursor"], 1e-12)

    def test_spatial_port(self):
        s = m.Chain("internal", "shared", 0, 8, 0)
        layer = s.evolve("layer")
        patch = s.evolve("patch")
        self.assertGreater(layer["fraction"], patch["fraction"])
        self.assertGreater(layer["pulse"], 0.)
        self.assertLess(layer["fraction"], 1.)
