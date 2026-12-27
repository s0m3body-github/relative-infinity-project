from unittest import TestCase
from . import queries as q


class Cost(TestCase):
    def test_line(self):
        for degree,cost in enumerate((4,7,8),1):
            trials = q.design(4,1,degree)
            self.assertEqual(len(trials),cost)
            self.assertTrue(q.enough(4,1,degree,trials))
            for j in range(cost):
                self.assertFalse(q.enough(4,1,degree,trials[:j]+trials[j+1:]))

    def test_domain(self):
        t = q.design(4,1,1)
        self.assertFalse(q.enough(4,1,1,t,ring=True))
        self.assertFalse(q.enough(4,1,2,t))
        self.assertTrue(q.enough(4,1,3,q.design(4,1,3)))

    def test_centre(self):
        self.assertFalse(q.enough(3,1,1,[0,1,4]))
        self.assertTrue(q.enough(2,1,2,[0,1,2,3]))
