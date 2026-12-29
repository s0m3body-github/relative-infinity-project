from unittest import TestCase
import numpy as np
from .band import power, residual


class Control(TestCase):
    def test_sine(self):
        time = np.arange(10000)/500
        x = 4*np.sin(4*np.pi*time)
        for signal in (x,7-x, x+12*np.cos(80*np.pi*time)):
            v,w = power(signal)
            self.assertAlmostEqual(v,8.,places=10)
            self.assertAlmostEqual(w,8.,places=10)
        with self.assertRaises(ValueError):
            power(x[1:])

    def test_slope(self):
        xs = [1,2,7]
        ys = [1,5,12]
        values = residual(xs,ys)
        self.assertAlmostEqual(sum(values),0)
        self.assertAlmostEqual(sum(x*y for x,y in zip(xs,values)),0)
        self.assertEqual(residual([3],[1]),[0])
        self.assertEqual(residual(xs,[2*x+1 for x in xs]),[0]*3)
        self.assertEqual(residual([],[]),[])
