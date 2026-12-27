from unittest import TestCase
from . import orbitshift as o


class Shift(TestCase):
    def test_unobservable_translation(self):
        for n in range(2,7):
            p = tuple((i+1)%n for i in range(n))
            self.assertEqual(o.blind(p),1<<n)

    def test_five(self):
        p = (0,2,4,1,3)
        self.assertEqual(o.blind(p),12)
        self.assertEqual(o.classify(3,5,p),1)
        self.assertEqual(o.classify(3,6,p),0)
        self.assertIsNone(o.classify(1,2,p))
        self.assertEqual(o.route(3,o.compile_line(p)),5)

    def test_no_visible_hold(self):
        self.assertIsNone(o.classify(3,5,(0,2,4,1,3),faults=2))
