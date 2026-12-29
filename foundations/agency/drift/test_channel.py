from fractions import Fraction as F
import unittest

from .channel import A,C,H,prior,move,observe,margin,branch,process,D
from .pairs import pair,laws


class Channel(unittest.TestCase):
    def test_support(self):
        for h in (0,-1,1):
            w = prior(h)
            for k in ("-","I","O","B"):
                z = list(branch(w,k,7,5,4,7))
                self.assertEqual(sum(sum(m) for _,m in z),sum(w)*D)
                self.assertEqual(sum(margin(m,A) for _,m in z),0)
                self.assertEqual(sum(margin(m,H) for _,m in z),h*sum(w)*D)
                self.assertTrue(all(sum(m)>0 for _,m in z))

    def test_station(self):
        w = prior(1)
        self.assertEqual(move(w,8,8),tuple(256*m for m in w))
        self.assertEqual(sum(observe(w,"O",1,8,7))*16,7*128*sum(w))
        self.assertEqual(margin(move(observe(w,"I",1,8,8),8,0),C),0)

    def test_delay(self):
        self.assertEqual(pair("IO",8,8,8,8,0),F(1,2))
        self.assertEqual(pair("I-O",8,8,8,8,0),1)
        self.assertEqual(pair("IO",8,8,8,8,1),1)
        self.assertEqual(pair("I-O",6,4,8,8,0),F(19,32))
        self.assertEqual(pair("B",8,0,8,8,0),1)
        self.assertEqual(pair("I-O",8,0,8,8,0),F(1,2))

    def test_records(self):
        x,y = laws("OIOI",7,6,6,7)
        self.assertEqual(x,y)
        self.assertNotEqual(*laws("IOO",7,6,6,7))
        self.assertEqual(process(prior(),"-",8,8,8,8),{(0,0):tuple(D*m for m in prior())})
