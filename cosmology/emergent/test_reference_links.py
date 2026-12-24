"""Interval factors and station selection have different controls."""
import unittest
from . import reference_links as q


class Reference(unittest.TestCase):
    def test_motion(self):
        changed = q.factors({"plus":20.,"plus_end":10.},{"plus":30.,"plus_end":115.},100,"plus")
        self.assertAlmostEqual(changed["path"],.5)
        self.assertAlmostEqual(changed["rate"],0.)
        self.assertAlmostEqual(changed["growth"],.5)

    def test_clock(self):
        changed = q.factors({"minus":20.,"minus_end":10.},{"minus":25.,"minus_end":110.},100,"minus")
        self.assertAlmostEqual(changed["path"],0.)
        self.assertAlmostEqual(changed["rate"],.25)
        self.assertAlmostEqual(changed["growth"],.25)

    def test_far_edges(self):
        self.assertEqual(q.edges([0,1],1),[0])
        self.assertEqual(q.edges([0,1,2,6,7],1),[0,1,6,7])
        self.assertEqual(q.edges([0,1],4),[])
        self.assertEqual(q.edges([0,1,2,6,7],4),[2,6])
