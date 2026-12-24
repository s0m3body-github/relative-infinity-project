import unittest
import numpy as np
from .shape_poles import propose, offset
from .matrix_search import couplings


class PoleCoordinates(unittest.TestCase):
    def test_inverse_offset_rotates_and_recovers_each_physical_block(self):
        gs = [np.array([[[-.54,.02],[.02,-.5]]]*2)]*2+[np.array([[[-.51]]]*2)]
        u = np.random.default_rng(59).uniform(.36,.64,(14,11))
        p = propose(u,gs,8,"spd")
        self.assertEqual(len(p),len(u))
        pos = 0
        for j,s in ((0,1),(1,0),(1,1),(2,0),(2,1)):
            k = couplings("spin-matrix",p,j)[:,s]
            h = np.linalg.inv(k)+gs[j][s]
            width = 1 if j==2 else 2
            np.testing.assert_allclose(np.linalg.eigvalsh(h), np.sort(offset(u[:,pos:pos+width]),axis=1), atol=1e-12)
            pos += 1 if j==2 else 3
        np.testing.assert_array_equal(couplings("spin-matrix",p,0)[:,0],0)
        self.assertTrue((abs(propose(u,gs,2,"pd"))<=2).all())
