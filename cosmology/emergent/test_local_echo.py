"""Fixed paths and mirrored moving targets."""
import unittest
from . import local_echo as q
import numpy as np


class Paths(unittest.TestCase):
    def test_fixed(self):
        t = np.arange(577.)
        x = np.zeros_like(t)
        y = x+36.
        self.assertAlmostEqual(max(abs(q.local(t,x,y,t)-36)),0.)

    def test_mirror(self):
        t = np.arange(577.)
        x = .02*t
        y = 36-.01*t
        np.testing.assert_allclose(q.local(t,x,y,t),q.local(t,-x,-y,t),atol=1.e-10)
        self.assertLess(q.local(t,x,y,t)[-1],36.)

    def test_prefix(self):
        t = np.arange(401.)
        a = np.minimum(t,301.)
        v = q.prefix(t,a,np.ones_like(t),48)
        self.assertEqual(v["last_monotone"],301.)
        self.assertEqual(v["last_send"],192.)
        self.assertAlmostEqual(v["growth"],0.)
