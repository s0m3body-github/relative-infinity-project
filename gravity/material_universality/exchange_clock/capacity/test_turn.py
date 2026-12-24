import unittest

import numpy as np
from . import turn as t
from . import carry as c


class Turn(unittest.TestCase):
    def test_interchange(self):
        for layout in ("free","matched","wide"):
            u, v = c.mesh(64, layout, [[132], [233]])
            z = t.pair(u, v, 5/16, t.CONFIG)
            self.assertLess(z["swap"][:, :2].max(), 1.e-23)
            self.assertEqual(z["rewind"][:, 2:].max(), 0.)
            self.assertEqual(z["wraps"].max(), 0.)
            self.assertGreater(z["swap"][:, 2].max(), 0.)
            self.assertGreater(z["signed"].max(), 0.)
            self.assertGreater(abs(z["other"]).max(), 0.)
            if layout == "free":
                self.assertEqual(z["swap"][:, 5:].max(), 0.)
                self.assertEqual(z["relabel"][:, 5:].max(), 0.)
            if layout == "matched":
                self.assertGreater(z["swap"][:, 5:].max(), 0.)
        with self.assertRaises(ValueError):
            c.reduce([], t.CONFIG)

    def test_common_source(self):
        u, v = c.mesh(64, "wide", [[4567]])
        old = c.experiment(u, v, 2/16, c.BASE)
        z = t.pair(u, v, 2/16, t.CONFIG)
        for k in ("power","signed","coherent","flux"):
            np.testing.assert_allclose(z[k][:, :4], old[k][:, :4], atol=1.e-12)
