import unittest

import numpy as np


class TurnRecordTest(unittest.TestCase):
    def test_exact_echo_and_one_site_records(self):
        from . import turn_record as t
        from .tagloss import s

        vectors = t.paths()
        summed = vectors.sum(axis=1)
        np.testing.assert_array_equal(t.power(summed), np.eye(13, dtype=int)[6]*t.NORM)
        np.testing.assert_equal(t.power(vectors).sum(), t.NORM)
        reference = s.evolve(6, s.rotation(np.pi/4))
        np.testing.assert_allclose(t.power(vectors).sum(axis=0)/t.NORM,
                                   s.probability(reference, None)[1::2], atol=1e-13)

    def test_outer_paths(self):
        from . import turn_record as t

        # No first reverse jump can continue in the outgoing direction.
        vectors = t.paths()
        self.assertFalse(vectors[[0, 12]].any())
        for site in (-5, 5):
            distinct = vectors[site+6]
            nonzero = distinct[t.power(distinct) > 0]
            self.assertEqual(len(nonzero), 2)
            np.testing.assert_array_equal(nonzero[0], -nonzero[1])
            self.assertLess(t.outer_limit(nonzero), t.measured(5)[0]-2*t.measured(5)[1])

    def test_two_arm_extrema(self):
        from . import turn_record as t
        v = t.paths()[11]
        active = v[t.power(v) > 0]
        self.assertEqual(t.power(active[0]-active[1])/t.NORM, t.outer_limit(active))
