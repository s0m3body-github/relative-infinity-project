"""A failed appointment cannot erase a previous observation or earn a sign credit."""
import unittest
import numpy as np
from . import service as s


class Service(unittest.TestCase):
    def test_denominator(self):
        self.assertEqual(s.fraction([[1,1],[0,0],[0,1]],4),[.25,.5])

    def test_history(self):
        first = np.arange(98).reshape(49,2)
        second = np.zeros_like(first)
        z,e = s.with_prior([(first,.2),(second,.1)])
        self.assertEqual(e,.2)
        np.testing.assert_array_equal(z[:,0:2],second)
        np.testing.assert_array_equal(z[16,2:],first[16:].ravel())

    def test_free_control_rotates_only_one_rotor(self):
        record = dict(record=1.e-13,mismatch=[],work=0.,relative=1.)
        self.assertFalse(s.failed_symmetry("free",record))
        self.assertTrue(s.failed_symmetry("moving",record))
        record["record"] = 1.e-4
        self.assertTrue(s.failed_symmetry("free",record))

    def test_symmetry(self):
        self.assertEqual(s.other("a","ppn"),("b","nnp"))
