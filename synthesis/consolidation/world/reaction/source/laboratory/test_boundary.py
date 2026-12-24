"""Paired open-boundary and interpolation checks defined before the repair."""
import unittest
import numpy as np
from . import boundary as b


class Images(unittest.TestCase):
    def test_reflection(self):
        for size in (4,8):
            for degree in range(size):
                a = np.arange(15,dtype=float)
                poly = (a/15)**degree
                y = b.matrix(15,18,size,degree%2==1)@poly
                self.assertLess(float(max(abs(y-(np.arange(18)/30)**degree))),2.e-14)

    def test_smaller_box(self):
        fine = b.field.kernel(96)
        small = b.field.kernel(48)
        corrected = b.isolated(48,"common",1,8,limit=28)
        test = np.s_[5:23,0:15,0:17]
        self.assertLess(float(np.max(abs(fine[test]-corrected[test]))),
                        .001*float(np.max(abs(fine[test]-small[test]))))
        self.assertTrue(np.all(corrected[0]==0.))

    def test_empty(self):
        self.assertTrue(np.array_equal(b.isolated(48,"common",0,8,limit=28),
                                      b.field.kernel(48)[:28,:28,:28]))
