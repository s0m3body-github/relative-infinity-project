import unittest
from . import box as a


class Box(unittest.TestCase):
    def test_limit(self):
        z=a.bound((0.,)*6,(0.,)*6)
        self.assertAlmostEqual(z["lower"],.0028271402569)
        self.assertEqual(z["remainder"],0.)

    def test_subdivision(self):
        c,h=a.initial(5)
        self.assertAlmostEqual(c[0]-h[0],-.005)
        self.assertAlmostEqual(c[2]+h[2],.005)
        w=a.bound(c,h)
        self.assertLess(w["lower"],w["central"])

    def test_relevance(self):
        self.assertEqual(a.active("X-Z- W low"),(0,1))
        self.assertEqual(a.active("Z-X+ W high"),(0,1,2,3))
        self.assertEqual(a.active("X+Z- S high"),(0,1,5))
