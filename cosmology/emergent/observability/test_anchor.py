"""Score nested sets and an independent fair endpoint pair without losing branches."""
import unittest
from . import anchor as a


class Anchor(unittest.TestCase):
    def test_denominators(self):
        z = a.count([dict(score=[1,1]),dict(missing=True),dict(blocked=True)])
        self.assertEqual(z,[1/3,2/3])
        self.assertEqual(a.count([dict(missing=True)]),[0.,0.])

    def test_angles(self):
        self.assertEqual(a.keys(2),[-2,-1,0,1,2])
        self.assertEqual(a.keys("pair"),[-8,8])
        self.assertEqual(len(set(a.grid())),144)
