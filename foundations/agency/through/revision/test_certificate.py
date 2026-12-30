import unittest
from . import certificate as c


class Checks(unittest.TestCase):
    def test_eight(self):
        row = c.initial()
        self.assertEqual(row["triple_laws"],56)
        self.assertLess(c.F(row["low"][1]), c.F(5,2))
        self.assertGreater(c.F(row["high"][0]), c.F(5,2))

    def test_tampering(self):
        with self.assertRaises(ValueError):
            c.confirm(4, [[0,"1"]], [[2,"1"]], c.F(1))
