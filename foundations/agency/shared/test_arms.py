from itertools import product
import unittest

from .arms import step, majority, support, classify


class Arms(unittest.TestCase):
    def test_blind_at_one(self):
        left = majority(4,3)
        right = majority(4,0)
        self.assertEqual((support(left), support(right)), (7,14))
        for b,m,u in product(range(2),repeat=3):
            for mask in [0,1,2,4,8]:
                self.assertEqual(step(left,m,u,b,mask), step(right,m,u,b,mask))
            self.assertNotEqual(step(left,m,u,b,3), step(right,m,u,b,3))

    def test_hold_and_hidden(self):
        f = majority(4,0)
        self.assertEqual(step(f,1,0,1,0), (0,0))
        self.assertEqual(step(f,1,0,1,0,"hold"), (1,0))
        self.assertEqual(step(f,1,1,1,0,"silent"), (1,0))

    def test_endpoint_classes(self):
        row = classify(0)
        self.assertEqual(row["programs"],64)
        self.assertEqual(row["monotone"],1)
        self.assertEqual(row["supports"],[15])
