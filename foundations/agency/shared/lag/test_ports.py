from unittest import TestCase
from .ports import (ISOLATED, CROSS, SORT, COPY, aligned, table, channels,
                    essential, tap, monotone, synchrony)


class Ports(TestCase):
    def test_strong_control_and_weak_readout(self):
        self.assertEqual(essential(ISOLATED), (1,2))
        self.assertEqual(essential(CROSS), (2,1))
        self.assertEqual(essential(SORT), (3,3))
        self.assertTrue(monotone(SORT))
        for f in (CROSS,SORT):
            self.assertEqual(channels(f),channels(ISOLATED))
            self.assertNotEqual(channels(f,1,3),channels(ISOLATED,1,3))
        self.assertNotEqual(channels(COPY),channels(ISOLATED))

    def test_feedback_histories(self):
        for source in (ISOLATED,CROSS,SORT,COPY):
            self.assertEqual(synchrony(source,0,4),synchrony(ISOLATED,0,4))
        for word in range(16):
            self.assertEqual(synchrony(SORT,word,4),synchrony(ISOLATED,word,4))
        self.assertNotEqual(synchrony(COPY,1,4),synchrony(ISOLATED,1,4))

    def test_single_wire(self):
        self.assertEqual(len({tap(f) for f in aligned()}),16)

    def test_identity_class(self):
        for n in range(2,5):
            count = 1 << ((1<<n)-2)
            mixed = table(n,count-1)
            self.assertEqual(channels(mixed),channels(tuple(range(1<<n))))
            self.assertEqual(len(set(mixed)),1<<n)
            if n>2:
                self.assertEqual(essential(mixed),((1<<n)-1,)*n)
                self.assertFalse(monotone(mixed))
