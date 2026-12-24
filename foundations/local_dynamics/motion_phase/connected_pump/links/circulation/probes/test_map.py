"""Physical controls on a complete trajectory, including a signed cut current."""
import unittest
import numpy as np


class CompareMaps(unittest.TestCase):
    def test_correct_slot_and_time(self):
        from . import maps as m
        for sign in (-1,1):
            for loc in (4,6):
                d = m.path(2.5, loc, .25, sign)
                self.assertAlmostEqual(sum(z[2] for z in d),2.75)
                self.assertEqual(d[-1][1],sign)
                self.assertEqual([(a,b) for a,b,t in d if a==b],
                                 [(sign*loc/20,sign*loc/20)])

    def test_return_and_shared_phase(self):
        from . import maps as m
        k = np.array([-.8,.2,1.3])
        v = np.eye(3,dtype=complex)
        a,b = m.launch(v,k,.08)
        np.testing.assert_allclose((a.conj()*b).real,v.real,atol=1.e-12)
        self.assertAlmostEqual(m.distance(v,1j*v),0.,delta=1.e-12)
        self.assertGreater(m.distance(v,np.diag([1j,1.,1.])),.1)

    def test_motion_and_refinement(self):
        from . import maps as m
        base = dict(n=12,r=8,keep=56,per=1024,limit=.28)
        a = m.run(.5,4,.1,1,0.,base)
        b = m.run(.5,4,.1,-1,0.,base)
        c = m.run(.5,4,.1,1,0.,dict(base,limit=.07,per=2048))
        for method in ("wave","local"):
            for k in ("camera","boundary","cell_flux","centroid"):
                self.assertAlmostEqual(a["last"][method][k],-b["last"][method][k],delta=2.e-5)
        self.assertLess(c["last"]["map_error"],a["last"]["map_error"])
        self.assertLess(a["max_action_error"],1.e-9)
        self.assertLess(a["cut_error"],1.e-9)
        self.assertGreater(a["last"]["wave"]["band0"],0.)
        self.assertLessEqual(a["last"]["wave"]["band0"],1.000001)
