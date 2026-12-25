import unittest
from . import queries as q


class Queries(unittest.TestCase):
    def test_selected(self):
        for n,indices in q.EXPECTED.items():
            first,edges = q.changes(1024,n)
            self.assertEqual(indices,edges)
            if n in (18,35,3072):
                self.assertEqual(first,int(n==18))

    def test_grey(self):
        self.assertEqual(q.gray(353)["counts"],[176,88,44,22,11,6,3,1,1])
        self.assertFalse(q.gray(353)["flags"])

    def test_threshold_necessity(self):
        first,edges = q.changes(1024,3072)
        for j in edges:
            self.assertNotEqual(q.predict(first,edges,j),q.predict(first,edges,j-1))
            reduced = [x for x in edges if x!=j]
            self.assertEqual(q.predict(first,reduced,j),q.predict(first,reduced,j-1))
