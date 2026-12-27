from unittest import TestCase
from . import access as a


class Intervention(TestCase):
    def test_orders(self):
        for k in range(5):
            n,mask = a.build(k)
            self.assertEqual(len(set(mask[:304])),304)
            self.assertEqual(n,304+2*k)
            self.assertTrue(all(mask))
            self.assertEqual(a.surviving(mask,15),8-2*k)

    def test_three(self):
        n,mask = a.build(3)
        for i in range(4):
            self.assertEqual(a.surviving(mask,15^(1<<i)),0)
        self.assertEqual(a.surviving(mask,15),2)

    def test_two(self):
        self.assertAlmostEqual(a.local(True),1.)
        self.assertAlmostEqual(a.local(False),0.)
