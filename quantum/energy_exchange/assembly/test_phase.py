"""An initial two-particle density operator includes all pair measurements."""
import unittest
import numpy as np
from . import phase as p
from . import collision as c


class Correlation(unittest.TestCase):
    def test_partial_trace(self):
        for t in (0., 2.4):
            a = p.launch(16, .55, t)
            b = p.reflect(a)
            x, y, z = np.ogrid[:16, :16, :16]

            def lift(f):
                g = f[x-z, y-z]/4
                self.assertLess(np.linalg.norm(g-g.transpose(2, 0, 1)), 1e-12)
                return g.reshape(-1, 16)

            m = lift(a)
            v = lift(b)
            self.assertAlmostEqual(c.norm2(m), 1.)
            self.assertLess(np.linalg.norm(m@v.conj().T), 1e-12)
            ref = (m@m.conj().T+v@v.conj().T)/2
            for phase in (1, -1, 1j, np.exp(1j*.7)):
                h = (m+phase*v)/np.sqrt(2)
                self.assertLess(np.linalg.norm(h@h.conj().T-ref), 1e-12)

    def test_free_focus(self):
        a = p.launch(128, .55, 7.)
        z = c.propagate(a, 0, 1, [7.])[0][0]
        self.assertLess(np.sqrt(c.norm2(z-p.launch(128, .55, 0.))), 1e-11)

    def test_interacting_reflection(self):
        a = p.launch(64, .4, 3.)
        z = c.propagate(a, -2, 1, [4.])[0][0]
        for w in (-1, 1j):
            y = c.propagate(a+w*p.reflect(a), -2, 1, [4.])[0][0]
            self.assertLess(np.sqrt(c.norm2(y-z-w*p.reflect(z))), 1e-11)
        self.assertEqual((z-p.reflect(z))[0, 0], 0.)

    def test_no_contact_fringe_without_interaction(self):
        row = p.trial(128, .55, 0, 8, True)
        self.assertEqual(row["flags"], [])
        self.assertLess(max(abs(r["cos"]["contact"]) for r in row["trace"]), 1e-11)
