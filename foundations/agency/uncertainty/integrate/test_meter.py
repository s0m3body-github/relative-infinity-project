from unittest import TestCase
from . import meter as m


class Meter(TestCase):
    def test_support(self):
        terms = m.products()
        self.assertEqual([len(x) for x in terms],[8,90,90])
        self.assertEqual([sum(i==j for t,i in terms[1])-2 for j in range(4)],[26,19,14,23])

    def test_partitions(self):
        self.assertEqual(m.partition((0,0,1,1,2,2,3,3)),.875)
        self.assertEqual(m.partition(tuple(range(8))),.75)
        self.assertEqual(m.partition((0,1,1,1,1,1,1,1)),.75)

    def test_read(self):
        for i in range(4):
            self.assertLess(m.station(i)["error"],1e-10)
