"""Separate mechanical and propagation requirements on the four bands."""
import unittest
from math import pi
import numpy as np
from . import limit as v


class BandTest(unittest.TestCase):
    def test_face_and_peak(self):
        for j in range(4):
            q = np.array([pi,0.,0.])
            w,velocity = v.wave(q,j)
            self.assertAlmostEqual(w/pi,[2/pi,7/(3*pi),8/(3*pi),1][j])
            self.assertLess(np.linalg.norm(velocity),1.e-14)
            self.assertEqual(np.linalg.norm(v.wave(q*.5,j)[1])>1,j>1)

    def test_recoil(self):
        for j in range(4):
            result = v.probe(j,4,0)
            self.assertEqual(bool(result["lines"][0]["roots"]),j!=3)
            self.assertFalse(result["lines"][-1]["roots"])
        self.assertFalse(v.probe(0,1,1)["lines"][0]["roots"])

    def test_symmetry(self):
        for j in range(4):
            k = np.array([.3,-.4,.78])
            w,velocity = v.wave(k,j)
            self.assertAlmostEqual(v.wave(-k,j)[0],w)
            self.assertLess(np.linalg.norm(v.wave(-k,j)[1]+velocity),1.e-15)
            self.assertGreater(np.linalg.norm(np.cross(k,velocity)),1.e-7)
