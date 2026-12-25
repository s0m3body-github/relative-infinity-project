"""Check the replay population, including passing siblings."""
import unittest
from . import mesh


class Mesh(unittest.TestCase):
    def test_population(self):
        old = mesh.exclusions()
        self.assertEqual(len(old),35)
        self.assertEqual(len(mesh.keys()),44)
        self.assertTrue(old < mesh.keys())
        self.assertTrue(all(k[:-1]+t in mesh.keys() for k in old for t in "pn"))

    def test_signed_extreme(self):
        self.assertEqual(mesh.worst({"p":-3.,"n":2.}),["p",-3.])
        self.assertIsNone(mesh.worst({}))
