from unittest import TestCase
from itertools import product
from . import receiver as r


class Physical(TestCase):
    def test_controller(self):
        for word in product(range(4),repeat=4):
            answer = all(x<2 for x in word) or word.count(0)>=3
            self.assertEqual(r.walk(word)[0],answer)
            self.assertEqual(r.delayed(word)[0],answer)
        self.assertEqual(r.classes(),[1,3,4,4,2])

    def test_limited(self):
        self.assertTrue(r.walk((0,0,0,3))[0])
        self.assertFalse(r.walk((0,0,1,3))[0])
        self.assertFalse(r.walk((0,0,0,3),short=True)[0])

    def test_action(self):
        for bit in (0,1):
            self.assertLess(r.strike(bit,1.,.04)["error"],1e-8)
