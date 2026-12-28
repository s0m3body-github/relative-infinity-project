import unittest

import numpy as np

from .orbit import bounds, certified, SCALE, grid, encode, MAX


class HoldTest(unittest.TestCase):
    def test_exact_orbit(self):
        # A quarter turn of mode 1 rotates mode 2 by a half turn.
        b=np.array([[400,300,120,160],[800,0,0,0]],dtype=np.int64)
        self.assertEqual(bounds(np.array([-300,400,-120,-160]),b)[0],0)
        self.assertLessEqual(bounds(np.array([-300,400,-120,-160]),b)[1],2)
        # Sparse phases need not be identified by the cubic invariants.
        x=np.array([0,0,500,0,500,0])
        y=np.array([[0,0,-500,0,500,0]])
        self.assertGreater(bounds(x,y)[0],0)

    def test_known_distance(self):
        # One mode, radii 5 and 10 detector units.
        lo,hi=bounds(np.array([300,400]),np.array([[600,800],[0,2000]]))
        self.assertLessEqual(lo,500**2)
        self.assertGreaterEqual(hi,500**2)
        self.assertLess(hi-lo,10)
        self.assertFalse(certified(100**2,504**2,404))
        self.assertTrue(certified(100**2,505**2,404))
        self.assertFalse(certified(700**2,100**2,404))

    def test_table(self):
        g=grid()
        for k in (0,1,100,MAX-1,MAX,2*MAX+1,4*MAX-1):
            t=(k%MAX)/MAX
            z=(1j**(k//MAX))*(1+1j*t)/(1-1j*t)
            for j in range(1,9):
                r=z**j
                self.assertLess(abs(g[k,2*j-2]-SCALE*r.real),.50001)
                self.assertLess(abs(g[k,2*j-1]-SCALE*r.imag),.50001)

    def test_guard_and_origin(self):
        self.assertEqual(encode(["0.00001035","-0.00001065"]).tolist(),[104,-106])
        with self.assertRaises(ValueError):
            bounds(np.array([10**12,0]),np.array([[0,0]]))
        self.assertEqual(bounds(np.zeros(4,dtype=int),np.zeros((2,4),dtype=int)),(0,0))
