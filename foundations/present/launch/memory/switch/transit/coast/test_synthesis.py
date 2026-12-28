"""Minimum-gain synthesis, physical scaling and finite receiving ports."""
import unittest

import numpy as np

from ...crossing import E0
from ...spectrum import TURN
from ..internal import Contact
from ..pointer import transit
from .approach import H
from .passage import contacts
from .synthesis import design, pointer


class DelayedCopies(unittest.TestCase):
    def test_complex_moments(self):
        for n in (1, 3, 8, 16):
            for h in (H,-H):
                waits,weights,gain=design(n,h)
                self.assertEqual(len(set(waits)),2*n)
                self.assertGreater(min(waits),0.)
                self.assertLess(max(waits),TURN)
                self.assertAlmostEqual(sum(abs(weights)),gain)
                for k in range(-n,n+1):
                    self.assertLess(abs(weights@np.exp(.25j*k*waits)-(1+.25j*k*h)),2.e-12)
                extremal=np.cos(n*waits/4-np.arctan(n*h/4))
                self.assertAlmostEqual(weights@extremal,gain,places=12)
        with self.assertRaises(ValueError):
            design(16,0.)

    def test_ports(self):
        x=[(2,1.1),(0,-.8),(1,.4)]
        self.assertIsNone(pointer(x[:2],3))
        self.assertEqual(pointer(x,3),pointer(reversed(x),3))
        self.assertEqual(pointer(x,3)[1:],(1,0))
        with self.assertRaises(ValueError):
            pointer([x[0],x[0]],3)

    def test_shares(self):
        _,weights,gain=design(16,H)
        x=np.arange(1.,17.)[None,:]
        t=Contact(gain*contacts()["full"])
        full=transit(x,t,512,energy=E0/2)
        for f in (min(abs(weights))/gain,max(abs(weights))/gain):
            arm=transit(np.sqrt(f)*x,t,512,energy=f*E0/2)
            self.assertLess(abs(arm.kick[0]-f*full.kick[0]),1.e-9)
            self.assertLess(np.max(abs(arm.state-np.sqrt(f)*full.state)),1.e-9)
            self.assertLess(abs(arm.forward[0]-f*full.forward[0]),1.e-8)
