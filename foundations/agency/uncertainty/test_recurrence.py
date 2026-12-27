from itertools import product
from unittest import TestCase
from . import recurrence as c


class Record(TestCase):
    def test_incomplete(self):
        for k in range(1,7):
            self.assertTrue(all(c.compatible(bits,k) for bits in product(range(2),repeat=k)))
            self.assertFalse(c.compatible((0,)*k+(1,),k))
            self.assertTrue(c.compatible((1,)+(0,)*(k+3),2))

    def test_transient(self):
        bits = (1,0,0,0,0)
        self.assertTrue(c.compatible(bits,2))
        self.assertFalse(c.compatible(bits,2,cycle=True))
        self.assertTrue(c.compatible((0,1)*5,2,cycle=True))

    def test_enumerate(self):
        for k in range(1,5):
            full = c.machines(k,k+5)
            clean = c.machines(k,k+5,cycle=True)
            for x in product(range(2),repeat=k+5):
                self.assertEqual(c.compatible(x,k),x in full)
                self.assertEqual(c.compatible(x,k,cycle=True),x in clean)

    def test_count(self):
        for m in range(1,6):
            row = c.counts(7,m)
            for k in range(1,8):
                direct = sum(c.compatible(w,k) for w in product(range(2),repeat=k+m))
                self.assertEqual(row[k],direct)
