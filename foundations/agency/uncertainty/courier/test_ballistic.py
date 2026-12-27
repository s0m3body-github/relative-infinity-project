from fractions import Fraction as F
from unittest import TestCase
from . import ballistic as b


class Observer(TestCase):
    def test_radius(self):
        for v in (-1,0,1,2,3,4,5,8):
            cells = list(b.cells(v))
            self.assertEqual(sum(r-l for l,r in cells),1)
            for l,r in cells:
                order = b.route(v,(l+r)/2)
                self.assertEqual(sum(4 in e for e in order),sum(abs(v-x) for x in b.V))
                self.assertEqual(b.local(order),b.local(b.route(v,(2*l+r)/3)))

    def test_alone(self):
        data = b.frames(b.h.route()[0],"I")
        self.assertEqual(data[0][0],(1,"IXXXI"))
        self.assertEqual(data[10][0],(1,"IXIII"))
        self.assertEqual(data[11][0],(1,"XIIII"))

    def test_cut(self):
        self.assertIsNone(b.route(2,F(0)))
        self.assertIsNone(b.route(3,F(5,28)))
