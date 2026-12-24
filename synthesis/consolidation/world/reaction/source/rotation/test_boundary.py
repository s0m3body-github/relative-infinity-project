"""Finite-volume attribution before changing any physical prediction."""
import unittest
import numpy as np
from . import boundary as b
from .. import release as r, combined as c
from . import turn as t


class Boundary(unittest.TestCase):
    def test_return_and_bearings(self):
        for shape in ("sphere","product"):
            z = b.volume(32,16,shape,"pair",1,"clock")
            ref = t.modes(32,16,shape,"pair",c.ALPHA)
            np.testing.assert_allclose(z["B"],[x.sum() for x in ref[1:]],rtol=1.e-13)
            q,J = b.history(z,z["B"],z["D"],r.MASSES[0])
            self.assertLess(b.native(z,r.MASSES[0],q,J),1.e-10)
            np.testing.assert_allclose(J[:,2],-J[:,3],atol=1.e-12)
            self.assertGreater(np.max(abs(J[:,4])),1.e-6)

    def test_attribution(self):
        x,y = [b.volume(64,16,"sphere","four",side,"clock") for side in (1,2)]
        data = b.compare(x,y,r.MASSES[0])
        self.assertGreater(data["raw"][0],1.e-8)
        self.assertLess(max(data["both"]),1.e-10)
        self.assertLess(max(data["reverse"]),1.e-10)
        self.assertGreater(data["D"][0],1.e-8)
        self.assertGreater(data["B"][0],1.e-11)

    def test_cubic_volume_normalization(self):
        x,y = [b.volume(32,16,"product","pair",side,"half") for side in (1,4)]
        self.assertEqual(x["dt"],y["dt"])
        self.assertEqual(x["P"].shape,y["P"].shape)
        self.assertLess(np.max(abs(x["B"]/y["B"]-1)),.01)
        self.assertGreater(np.max(abs(x["B"]-y["B"])),.1)
