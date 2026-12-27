from unittest import TestCase
from . import carrier as c


class Receipt(TestCase):
    def test_deadlines(self):
        for mask in (0,1):
            step = c.fly(2,1,1,0,2,1,mask,"line")
            self.assertEqual(step.preview,1)
            self.assertEqual(step.display,mask)
            self.assertEqual(step.sign,1)
            self.assertEqual(step.ticks,(2,4,8))

    def test_copy(self):
        for pole in (0,1):
            args = (3,1,1,1,2,pole,1)
            self.assertEqual(c.fly(*args,"early").sign,1-pole)
            for path in ("line","fork","leak"):
                self.assertEqual(c.fly(*args,path).sign,pole)
            self.assertEqual(c.fly(*args,"old",write=True).sign,pole)
