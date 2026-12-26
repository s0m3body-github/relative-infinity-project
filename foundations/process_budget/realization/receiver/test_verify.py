from unittest import TestCase
from math import pi
import numpy as np
from . import verify as v


class Verify(TestCase):
    def test_completeness(self):
        for key in v.CHIPS:
            self.assertLess(v.detector(key,224)[1],.01)
            self.assertLess(v.detector(key,208)[1],.01)

    def test_degenerate_measurement(self):
        self.assertEqual(v.clique(np.zeros((2,33,4)))["labels"],1)
        self.assertEqual(v.clique(np.eye(6)[None,:,:])["labels"],6)

    def test_incomplete(self):
        with self.assertRaises((KeyError,ValueError)):
            v.review({})

    def test_missing_transfer(self):
        with self.assertRaises(ValueError):
            v.readings(60,200,1)
