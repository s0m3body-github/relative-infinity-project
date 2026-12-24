"""Only the 54.3944 eV point may contribute to this refit."""

import unittest
from . import geometry_holdout as gh


class Holdout(unittest.TestCase):
    def test_mask(self):
        names = [z[:3] for z in gh.st.columns()]
        vals = list(range(len(names)))
        data = gh.restrict(names, dict(full_signed=vals, weights=[(1, 1.0)]))
        self.assertEqual(len(data["full_signed"]), 570)
        self.assertEqual(data["active"], list(range(570)))
        names[-1] = (54.3943, 34, 68)
        with self.assertRaises(ValueError):
            gh.restrict(names, dict(full_signed=vals, weights=[(1, 1.0)]))
