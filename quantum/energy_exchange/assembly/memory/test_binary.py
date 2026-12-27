"""An effective triple flip has a simultaneous two-body calibration cost."""
import unittest
import numpy as np
from .. import collision as c
from . import binary as b


class Virtual(unittest.TestCase):
    def test_exact_four_channels(self):
        for delta in (8, 32, 128):
            for shift in (False, True):
                self.assertLess(b.check_full(8, delta, shift), 2e-10)

    def test_schur_term(self):
        n = 8
        u = c.diagonal(n, -2.)
        for sign in (-1, 1):
            v, w, k = b.fields(n, 2., 32, True, sign)
            ref = u.copy()
            ref[0, 0] -= 2*sign
            np.testing.assert_allclose(v-k**2/32, ref, rtol=0., atol=1e-14)
            np.testing.assert_allclose(w, u+32)

    def test_isolated_limit(self):
        plain = b.isolated(256, False)
        corrected = b.isolated(256, True)
        self.assertLess(corrected["full_error"], plain["full_error"])
        self.assertLess(corrected["drift"], 1e-9)

    def test_empty_spin(self):
        z = np.eye(12, dtype=complex)/np.sqrt(12)
        for sign in (-1, 1):
            v = b.fields(12, 0., 8, True, sign)
            y, _ = b.move(z, np.zeros_like(z), v, [2.])
            self.assertLess(np.linalg.norm(y[0, 0]-c.propagate(z, -2., 1, [2.])[0][0]), 1e-10)
            self.assertLess(np.linalg.norm(y[0, 1]), 1e-11)
