"""The detector receives only the final transverse momentum."""
import unittest

import numpy as np

from ..releases import original
from ..crossing import E0
from .track import Shaped, target
from .pointer import transit, observe


class PointerTest(unittest.TestCase):
    def test_blank_axis(self):
        t=Shaped(target(),1)
        x=np.zeros((2,16))
        z=transit(x,t,512,rate=1.01,tilt=.0001)
        np.testing.assert_allclose(z.kick,2*E0*1.01*np.sin(.0001))
        np.testing.assert_array_equal(observe(z.kick),[0,0])

    def test_mirror(self):
        x=np.arange(32,dtype=float).reshape(2,16)
        t=Shaped(target(),1)
        a=transit(x,t,1536,tilt=.0001,offset=.003)
        b=transit(x,Shaped(-target(),1),1536,tilt=-.0001,offset=-.003)
        np.testing.assert_allclose(a.kick,-b.kick,atol=1.e-9)
        np.testing.assert_allclose(a.forward,b.forward,atol=1.e-9)

    def test_weak_kick(self):
        x=np.arange(32,dtype=float).reshape(2,16)
        a=target()
        g=1.e-4
        t=Shaped(g*a,1)
        for timed in (False,True):
            z=transit(x,t,2048,timed=timed)
            np.testing.assert_allclose(z.kick/g,original(x,a),atol=.0001)
            self.assertLess(max(abs(z.defect)),.001)
