from unittest import TestCase
from . import path


class Path(TestCase):
    def test_rank(self):
        self.assertEqual(path.measure(3)["rank"], [3,2,1,0])
        self.assertEqual(path.measure(3)["replacement"], [None]*3)
        p = path.measure(4)
        self.assertEqual(p["replacement"],[4,5,4,5])
        self.assertEqual(p["rank"],[4]*5)
        self.assertTrue(p["mirror"])
        self.assertFalse(path.measure(6)["mirror"])

    def test_interior(self):
        self.assertEqual(path.measure(5)["missing"],[0,1,2,1,0])
        self.assertEqual(path.measure(7)["missing"],[0,1,0,3,0,1,0])

    def test_endpoint(self):
        z = path.measure(1)
        self.assertTrue(z["mirror"])
        self.assertEqual(z["replacement"], [None])
        self.assertFalse(z["flags"])
