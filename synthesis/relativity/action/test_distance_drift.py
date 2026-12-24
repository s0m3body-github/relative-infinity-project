import unittest
import numpy as np
from . import refit, epochs


class Distance(unittest.TestCase):
    def test_published_markers(self):
        for name in epochs.MARKERS:
            m=epochs.records.sightline()["markers"][name]
            self.assertAlmostEqual(refit.external(np.zeros((1,8)),(name,0))[0],m["external_fs"])
        for d in (8.5,13.85):
            np.testing.assert_array_equal(refit.galaxy((d,0)),refit.galaxy(d))
            for variant in (3,4):
                self.assertEqual(refit.galaxy((d,variant))[0],epochs.records.table("galaxy.csv")[round(d*20)][variant])
