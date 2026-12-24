import unittest
import numpy as np
from . import register as r


class Memory(unittest.TestCase):
    def test_unreported_error_keeps_the_bin(self):
        x=r.state(r.signs(0,"direction"),0.,(1,1j))
        rows=r.compare("3d",r.hist(x,r.s.PANELS["3d"]))
        self.assertEqual(len(rows),7)
        self.assertEqual(rows[0]["site"],-3)
        self.assertIsNone(rows[0]["se"])
        self.assertEqual(rows[0]["observed"],0.)

    def test_exact_echo(self):
        for kind in ("spin","direction"):
            for mask in (0,12,31):
                z=r.signs(mask,kind)
                p=r.state(z,.79,(1,1j))
                back=r.undo(p,z,.79,True)
                self.assertAlmostEqual(r.hist(back)[12],1.,places=12)

    def test_one_register_tracks_position(self):
        a=r.state(r.signs(0,"direction"),1.1,(1,1j))
        b=r.state(r.signs(0,"direction"),0.,(1,1j))
        for axis in (None,*r.s.PANELS.values()):
            np.testing.assert_allclose(r.hist(a,axis),r.hist(b,axis),atol=1.e-13)
        p=r.hist(r.state(r.signs(31,"direction"),np.pi/2,(1,1j)))
        np.testing.assert_allclose(p[6:19:2],np.array([1,6,15,20,15,6,1])/64,atol=1.e-13)
        with self.assertRaises(ValueError):r.reduce([])

    def test_preparation(self):
        for prep in ((1,1j),(0,1)):
            a=r.state(r.signs(0,"spin"),0.,prep)
            ref=r.s.evolve(6,r.s.rotation(np.pi/4),initial=prep)
            for proj in (None,*r.s.PANELS.values()):
                np.testing.assert_allclose(r.hist(a,proj)[5:20],r.s.probability(ref,proj),atol=1.e-13)
