"""Cross-check complete remote results against local detector recomputation."""

import unittest
from . import geometry_compare as gc


class Check(unittest.TestCase):
    def test_hashes(self):
        with self.assertRaises(ValueError):
            gc.check({"inputs": {"0": "a"}}, {"inputs": {"0": "b"}})
