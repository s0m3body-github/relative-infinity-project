"""Protect identical event indices across all parents and empty control panels."""

import unittest
import warnings
import numpy as np
from . import finite_joint as fj


class Layout(unittest.TestCase):
    def test_control_without_a_third_shell(self):
        data = {"extension": (np.arange(6).reshape(3, 2), np.empty((1, 0)))}
        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            y, z = fj.extract(data, np.array([1, 2]))["extension"]
        np.testing.assert_array_equal(y, [[2, 3], [4, 5]])
        self.assertEqual(z.shape, (2, 0))

    def test_mismatched_nonempty_labels(self):
        data = {"parent": (np.zeros((4, 2)), np.zeros((3, 1)))}
        with self.assertRaises(ValueError):
            fj.extract(data, np.array([1, 2]))
