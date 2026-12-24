"""Reinstate all priority angular and 54 eV counts before crediting a distribution."""

import unittest
from . import geometry_joint as gj


class Joint(unittest.TestCase):
    def test_columns(self):
        full = gj.labels()
        self.assertEqual(len(full), 406)
        self.assertTrue(set(gj.gp.labels()).issubset(set(full)))
        self.assertEqual(len(set(full)), 406)
        self.assertEqual(len([v for v in full if v[0] == 54]), 22)
