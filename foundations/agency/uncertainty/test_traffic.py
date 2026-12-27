from unittest import TestCase
from . import traffic as t


class Routing(TestCase):
    def test_roundtrip(self):
        for size in (2,3,7,9,16):
            l = size//2
            r = size-l
            for phase in (0,1):
                sample = (phase,l,(1<<l)-1,r,(1<<r)-1)
                word = t.pack(size,*sample)
                self.assertEqual(t.unpack(size,word),sample)
                self.assertLess(word,1<<t.cost(size))
            self.assertRaises(ValueError,t.pack,size,0,size,0,1,1)

    def test_tick(self):
        for rows in ([0,0,4],[31,8,0],[5,4,0]):
            state = t.prepare(5,rows)
            for i,row in enumerate(rows):
                for j in range(i,5-i):
                    self.assertEqual(state[j]&1,(row>>j)&1)
                state = t.move(t.space(5),state)
