import unittest
import numpy as np
from . import routing as r


class Branches(unittest.TestCase):
    def test_paths(self):
        tree = r.layout()
        self.assertEqual(len(tree),14)
        self.assertEqual(sorted(j for d,j,t in tree),list(range(1,15)))
        for i in range(15):
            token = 0
            labels = []
            for depth,j,partner in tree:
                if token==partner:
                    labels.append(j)
                    if i>=j:
                        token = j
            self.assertEqual(token,i)
            self.assertEqual(labels,r.path(i))
            self.assertIn(len(labels),(3,4))

    def test_fixed_graph(self):
        a,b = [r.routed(i) for i in (0,14)]
        for col in (0,1,2,4):
            self.assertTrue(np.array_equal(a[col],b[col]))
        self.assertTrue(np.array_equal(a[3][1:],b[3][1:]))
        self.assertEqual(len(a[4]),28)
        self.assertEqual(len(a[0]),16)
        self.assertEqual(len(r.routed(20)[-1]),14)
        self.assertEqual(r.routed(21)[1][1],0)

    def test_no_external_counter(self):
        for i in range(15):
            speeds = np.zeros(15)
            speeds[i] = r.V
            self.assertEqual(r.identity(speeds),i)
        self.assertEqual(r.identity(np.zeros(15)),-1)
        self.assertEqual(r.identity(np.ones(15)),-1)

    def test_same_samples(self):
        self.assertEqual([r.region(i) for i in range(20)],list(range(15))+[7,8,8,8,9])
