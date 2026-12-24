import unittest

import numpy as np
from . import integer as m
from . import integer_audit as a


class Audit(unittest.TestCase):
    def test_motion_required(self):
        # The reversible right-first rule must leave these 8-bit inputs
        # unchanged, even though the same incident pulses can mix at 24 bits.
        self.assertTrue(a.freeze(512, 8)["certified"])
        self.assertFalse(a.freeze(512, 10)["certified"])
        self.assertFalse(a.freeze(256, 8)["certified"])
        u, v = m.mesh(512, "free", [[12431, 512, 0, 0]])
        p, q = m.incoming(u, v, 5/16)
        x, y = m.run(u, v, p, q)
        np.testing.assert_array_equal(x[:, :, 2, 0], p[:, :, 2, 0])
        np.testing.assert_array_equal(y[:, :, 2, 0], q[:, :, 2, 0])
        self.assertGreater(np.max(abs(x[:, :, 2, -1]-p[:, :, 2, -1])), .01)
        self.assertGreater(np.max(abs(y[:, :, 2, -1]-q[:, :, 2, -1])), .001)

    def test_inputs(self):
        with self.assertRaises(ValueError):
            a.review({})
        with self.assertRaises(ValueError):
            a.review({"modes": [], "rules": ["rounded"]})
