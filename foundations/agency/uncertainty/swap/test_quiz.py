from unittest import TestCase
from . import quiz as q


class Challenge(TestCase):
    def test_limit(self):
        for x in (0,1,3,7):
            self.assertEqual(len(q.design(x,3,"clean")),1)
        self.assertEqual(len(q.design(3,5,"clean")),2)
        self.assertEqual(len(q.design(3,5,"damage")),1)
        self.assertEqual(q.receive(3,5,5,(1,2),"clean"),1)
        self.assertIsNone(q.receive(3,0,5,(1,2),"clean"))

    def test_guard(self):
        self.assertEqual(q.limit({0:1},1),None)
        self.assertEqual(q.limit({4:1},1)["blocks"],2)
        self.assertEqual(q.limit({1:1},1)["blocks"],7)
