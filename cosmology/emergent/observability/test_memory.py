"""Tests for a fixed scalar reader and erasure by replacing the carried rotor."""
import unittest
import numpy as np
from . import memory as m


class Memory(unittest.TestCase):
    def test_strict(self):
        bank = {"pp":[0.,.5],"pn":[2.],"nn":[3.],"np":[-5.]}
        self.assertEqual(m.choose(bank,.5)["advantage"],1.5)
        self.assertEqual(m.choose(bank,1.25)["advantage"],0.)
        self.assertEqual(m.choose(bank,-5.)["choice"],"np")

    def test_reset(self):
        self.assertEqual(m.reset_groups(),{"p":{"pp":1,"nn":1,"np":1,"pn":1},
                                           "n":{"pp":1,"nn":1,"np":1,"pn":1}})

    def test_last_label(self):
        for path in m.paths():
            self.assertEqual(m.invert(path[-1],m.q.products(path)),path)

    def test_drift(self):
        p = np.array([3.,1.])
        l = np.array([.25,-.25])
        a,b = m.rotor.coast(p,l,1.,m.gap("i"))
        self.assertEqual(a[0],3.+.25*72.375)
        self.assertEqual(b[1],-.25)
        self.assertEqual(m.gap("d"),72.125)
