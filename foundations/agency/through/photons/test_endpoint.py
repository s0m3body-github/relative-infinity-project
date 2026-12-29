from unittest import TestCase
from .endpoint import outside


class Boundary(TestCase):
    def test_support(self):
        self.assertTrue(outside(1.,1.))
        self.assertTrue(outside(-1.,1.))
        self.assertFalse(outside(.99,1.))
        self.assertFalse(outside(0.,0.))
        self.assertTrue(outside(.01,0.))
