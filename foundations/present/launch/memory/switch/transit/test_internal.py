"""Exercise the missing traces and compare a transverse boost with internal motion."""
import unittest

import numpy as np

from ..releases import matrix
from ..crossing import E0
from .internal import Contact, residual, direct
from .pointer import transit


class InternalTest(unittest.TestCase):
    def test_complete(self):
        for j in range(16):
            for k in range(j,16):
                a=np.zeros((16,16))
                a[j,k]=a[k,j]=1.
                self.assertLess(residual(Contact(a),a),1.e-9)

    def test_pure_energy(self):
        # The old trace-free apparatus cannot distinguish this excitation from zero.
        a=np.zeros((16,16))
        a[0,0]=a[1,1]=1.
        t=Contact(.001*a)
        x=np.zeros((3,16))
        x[0,0]=2.
        x[1,1]=2.
        result=direct(x,t,2048)
        np.testing.assert_allclose(result.difference,[.002,.002,0.],atol=1.e-8)

    def test_direction(self):
        x=np.arange(32,dtype=float).reshape(2,16)
        t=Contact(matrix("full")/4)
        control=transit(x,t,2048)
        common=direct(x,t,2048,lateral=.01)
        np.testing.assert_allclose(common.difference,control.kick,atol=.0002)
        np.testing.assert_allclose(common.p1+common.p2,2*E0*.01,atol=1.e-8)
        opposite=direct(np.zeros_like(x),t,1024,relative=.01)
        np.testing.assert_allclose(opposite.difference,2*E0*.01)
        self.assertLess(max(abs(common.defect)),.001)
