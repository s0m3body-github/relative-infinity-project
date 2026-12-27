from unittest import TestCase
from . import target as t


class Response(TestCase):
    def test_cells(self):
        for state in range(4):
            for bad in (0,1):
                a,b = t.record(state//2,state%2,bad)
                self.assertEqual(2*a+b,min(state+bad,3))
        self.assertEqual(t.controls(0,1),1)
        self.assertEqual(t.controls(3,2),1)
        self.assertEqual(t.controls(7,2),0)
        self.assertEqual(t.controls(0,3),0)

    def test_delivery(self):
        for hop in (1,2):
            self.assertEqual(t.judge(1,1,1,0,hop,1.),1)
            self.assertEqual(t.judge(1,1,0,0,hop,1.),0)
        self.assertEqual(t.judge(0,0,0,0,4,1.),0)
        self.assertEqual(t.judge(0,0,0,0,1,1.8),0)

    def test_updates(self):
        for f in (0.,.3,.9,1.):
            self.assertFalse(t.blocks(f)["flags"])
