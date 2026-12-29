from unittest import TestCase
from .gate import presence, report, aperture, test_pair


class SpikeGate(TestCase):
    def test_window(self):
        a = [-351,-350,-50,0,50,350]
        self.assertEqual(presence(a), (True,True))
        self.assertEqual(presence([-50,350]), (False,False))
        self.assertEqual(presence([]), (False,False))
        self.assertEqual(presence([-60]), (True,False))

    def test_trigger(self):
        for i in range(8):
            for j in range(8):
                a,b = i/7,j/7
                self.assertAlmostEqual(report(a,b,1),(1+a-b)/2)
                self.assertAlmostEqual(report(a,b,-1),(1+b-a)/2)
                self.assertAlmostEqual(report(a,a,1),.5)
        self.assertAlmostEqual(report(1,0,1),1)
        self.assertAlmostEqual(report(1,0,-1),0)

    def test_limits(self):
        full,weighted,error = aperture()
        self.assertGreater(full,weighted)
        self.assertLess(error,1e-4)
        a,b = (0.,40,3,7),(.2,40,1,39)
        front,reply = test_pair(a,b,1,100)
        self.assertEqual(front["delta"],-.05)
        self.assertAlmostEqual(reply["delta"],.8)
        self.assertGreater(reply["lower"],0)
