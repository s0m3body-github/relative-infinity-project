"""Input and exclusion checks, independent of the slope comparison."""
import unittest
import numpy as np
from . import data as d


class DataTest(unittest.TestCase):
    def test_digest_before_decode(self):
        with self.assertRaises(ValueError):
            d.decode('Exp1A.RData', b'unrelated file')

    def test_conditions(self):
        group = d.groups([1, 1, 2, 1], [1, 2, 1, 1])
        self.assertEqual([x.tolist() for x in group], [[0, 3], [1], [2]])

    def test_difficulty(self):
        level = np.array([3, 5, 7, 9] * 2)
        signs = np.repeat([2, 1], 4)
        inputs = dict(S1Sign=signs, S1Level=level + 12 * (signs == 1))
        self.assertEqual(d.difficulty('2A', inputs).tolist(), [0, 1, 1, 2]*2)
        self.assertEqual(d.difficulty('2B', inputs).tolist(), [0, 0, 1, 1]*2)

    def test_exclude_after_estimation(self):
        ones = np.ones(16)
        f = dict(TrialCor=ones.copy(), Participant=ones, SOA=ones, S2Diff=ones,
                 RT1=np.arange(16.), RT2=np.arange(16.), IRI=ones*101)
        f['IRI'][0] = 100
        f['RT1'][-2:] = [900, 1e5]
        f['TrialCor'][-1] = 0
        counts, ok = d.keep('scale', f)
        self.assertEqual(counts, [16, 15, 14, 13])
        self.assertEqual(np.flatnonzero(ok).tolist(), list(range(1, 14)))
