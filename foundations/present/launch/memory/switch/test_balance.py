import unittest

import numpy as np

from .balance import split, classify, record
from .crossing import E0, J, along
from .spectrum import Profile, TURN


class BalanceTest(unittest.TestCase):
    def test_split(self):
        x=np.arange(32,dtype=float).reshape(2,16)
        a,b=split(x,.51)
        np.testing.assert_allclose(a*a+b*b,x*x)
        np.testing.assert_allclose(a@J@a.T+b@J@b.T,x@J@x.T,atol=1.e-10)
        with self.assertRaises(ValueError):
            split(x,1.1)

    def test_half(self):
        x=np.arange(32,dtype=float).reshape(2,16)
        t=Profile(np.diag(np.tile([.05,-.05],8)))
        a=along(x,t,TURN,1024)
        b=along(split(x,.5)[0],t,TURN,1024,energy=E0/2)
        np.testing.assert_allclose(a.work/2,b.work,atol=1.e-8)
        np.testing.assert_allclose(a.time,b.time)
        np.testing.assert_array_equal(classify(record(b,b,False)),[-1,-1])

    def test_two_meters(self):
        class Meter:
            def __init__(self,y):
                self.work=np.array([y])
        a,b=Meter(.49),Meter(-.49)
        self.assertEqual(int(classify(record(a,b,False))[0]),0)
        self.assertEqual(int(classify(record(a,b,True))[0]),-1)
