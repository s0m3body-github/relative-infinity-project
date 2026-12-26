from unittest import TestCase
from . import five as f


class Five(TestCase):
    def test_positions(self):
        self.assertEqual(f.F,((1,0,0,0),(1,1,0,0),(0,1,1,0),(0,0,1,1),(0,0,0,1)))
        self.assertEqual(f.labels("both"),5)

    def test_empty_measurement(self):
        raw = [[0]*25]*5
        with self.assertRaises(ArithmeticError):
            f.upper(16,1,"90",raw)

    def test_empty_obstruction(self):
        with self.assertRaises(ArithmeticError):
            f.lower(32,2,"both",[0]*20,[0]*25)

    def test_convention(self):
        a = f.gram(4)
        self.assertTrue((a[0][2]-f.c.gram(4)[0][1]).contains(0))
        v = list(range(25))
        self.assertEqual(f.pack(f.unpack(v,1),1),v)
