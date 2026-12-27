from unittest import TestCase
from . import access as a


class Local(TestCase):
    def test_silent_controls(self):
        for body in (2,3):
            for lap in range(1,11):
                self.assertFalse(any(a.solve(body,(lap,),axis) for axis in "XYZ"))

    def test_direct(self):
        for axis in "XYZ":
            self.assertEqual(a.solve(1,(11,),axis),((11,axis),))
            self.assertEqual(a.solve(0,(12,),axis),((12,axis),))
        self.assertEqual(a.solve(1,(4,),"Y"),((4,"Z"),))
        self.assertFalse(a.solve(1,(4,),"X"))

    def test_premature_access(self):
        self.assertTrue(any(a.solve(i,tuple(range(1,11)),"X") for i in (2,3)))

    def test_empty(self):
        self.assertIsNone(a.solve(0,(),"X"))
