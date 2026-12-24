import unittest

import numpy as np
from . import integer as m
from . import links


class Replay(unittest.TestCase):
    def test_shears(self):
        rng = np.random.default_rng(42)
        shape = (5, 7, len(m.RULES), len(m.BITS), 3, 3)
        x, y = [np.rint(rng.normal(size=shape)*m.SCALE)/m.SCALE for _ in range(2)]
        t = rng.uniform(.002, .33, (5, 7, 1, 3, 1))
        for parity in (0, 1):
            a, b = m.step(x, y, t, parity)
            c, d = m.step(a, b, -t, parity)
            for before, after in ((x, c), (y, d)):
                np.testing.assert_array_equal(before[:, :, 2:], after[:, :, 2:])
                np.testing.assert_allclose(before[:, :, 0], after[:, :, 0], atol=2.e-14)
            self.assertGreater(abs(x[:, :, 1]-c[:, :, 1]).max(), 0.)

    def test_pulses(self):
        for layout in ("free", "wide"):
            u, v = links.mesh(32, layout, [927])
            a, b = m.incoming(u, v, 5/16)
            x, y = m.run(u, v, a, b)
            f, _, _ = links.solve(u, v, 5/16, retain=True)
            z = f[:, :, :, 0]
            right = (z[:, -1, 1:]+z[:, -1, :-1])/2
            left = np.diff(z[:, :, -1], axis=1)*2/m.MODES[:, None]
            norm = np.sqrt(np.diff(v, axis=1))[:, :, None, None]
            den = np.sqrt(np.diff(u, axis=1))[:, :, None, None]
            np.testing.assert_allclose(x[:, :, 0, 0], right*norm, atol=1.e-11)
            np.testing.assert_allclose(y[:, :, 0, 0], left/den, atol=1.e-11)
            c, d = m.run(u, v, x, y, inverse=True)
            np.testing.assert_array_equal(a[:, :, 2:], c[:, :, 2:])
            np.testing.assert_array_equal(b[:, :, 2:], d[:, :, 2:])
        with self.assertRaises(ValueError):
            m.reduce([])
