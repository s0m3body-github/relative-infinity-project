import unittest

from . import transfer as t


class Transfer(unittest.TestCase):
    def test_arrival(self):
        y,_,_,_,_ = t.build(t.c.SAMPLES[1],(0.,0.),(0.,0.),0.,False,False)
        self.assertEqual(y[8,0]+4,0)
        self.assertEqual(y[8,0]+5,1)
        self.assertEqual(y[8,0]+10,6)

    def test_polarity(self):
        for flip in (False,True):
            y,_,_,_,pr = t.build(t.c.SAMPLES[0],(0.,0.),(0.,0.),0.,False,flip)
            for i in pr:
                self.assertEqual(abs(y[i,4])>abs(y[i,5]),flip)

    def test_reference(self):
        self.assertTrue(t.c.guard()["safe"])
        for i in range(3):
            self.assertEqual(t.s.words(i+172),[[1,1],[0,1],[0,0]][i])
