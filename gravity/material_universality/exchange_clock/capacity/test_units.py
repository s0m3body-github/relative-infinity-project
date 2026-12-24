import unittest

import numpy as np
from . import carry as c, units as u


class Encoding(unittest.TestCase):
    def test_change_of_units(self):
        # On R'=2R, L'=L/4 the two shears see reciprocal gains.
        x, y = np.array([43.]), np.array([-15.])
        for a in (True, False):
            z, w, _ = c.shear(x, y, .125, .25, 1., a, 2048., ratio=8.)
            r, l, _ = c.shear(z, w, -.125, -.25, 1., a, 2048., ratio=8.)
            np.testing.assert_array_equal(x, r)
            np.testing.assert_array_equal(y, l)
            self.assertFalse(np.array_equal(z, x))

    def test_free_and_matched(self):
        for layout in ("free", "matched", "wide"):
            p, q = c.mesh(32, layout, [95])
            a = c.experiment(p, q, 5/16, u.CONFIG)
            b = c.experiment(p, q, 5/16, c.BASE)
            for k in ("power", "signal_error", "flux", "broken"):
                np.testing.assert_allclose(a[k][:, :3], b[k][:, :3], atol=1.e-14)
            self.assertEqual(a["rewind"][:, 2:].max(), 0.)
            self.assertLess(a["signal_error"][:, 3:, -1].max(), .0001)
            self.assertEqual(a["wraps"].max(), 0.)
            self.assertGreater(a["hidden"][:, 6].max(), 0.)
