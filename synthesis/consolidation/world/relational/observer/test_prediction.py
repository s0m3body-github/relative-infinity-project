"""Check the scoring convention separately from the dynamics."""
import unittest
from .prediction import overlap, ambiguity


class RecordBoxes(unittest.TestCase):
    def test_closed(self):
        self.assertTrue(overlap([0.],[.02]))
        self.assertFalse(overlap([0.],[.02001]))
        self.assertFalse(overlap([1.,0.],[1.,.04]))
        with self.assertRaises(ValueError):
            overlap([0.],[0.,0.])

    def test_worst_case_predictor(self):
        rows = [([0.],0.),([.019],1.),([.038],3.)]
        # Neighbours overlap. The extreme pair has no shared reading.
        result = ambiguity(rows)
        self.assertEqual(result["radius"],1.)
        self.assertEqual(result["conflicts"],[[0,1],[1,2]])
