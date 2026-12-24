"""Physical controls for an identifiability diagnostic, preserving the original law."""

import unittest
import numpy as np
from .. import brown as r
from . import gap


class Gap(unittest.TestCase):
    def test_exact_touch_and_opposite_sides(self):
        for p, sign in ((0.75, 1), (0.875, 0), (0.9375, -1)):
            self.assertEqual(np.sign(gap.distance(8.0, p, 0.125)), sign)
        self.assertAlmostEqual(gap.inverse(8.0, 0.9375, 0.125, 8.0), 0.5)
        self.assertEqual(gap.inverse(8.0, 1.0, 0.125, 8.0), 0.0)
        # Even with an overlap the two predictions at common s are distinct.
        for s in (0.0, 0.5, 1.0):
            self.assertGreater(8.0 / (1 - s * 0.125), 7.5 / (1 - s * 0.125))

    def test_scale_independence_and_archived_transfer(self):
        for k, r1, r2 in (
            (310.954, 0.216, 0.083),
            (328.138, 0.220, 0.084),
            (331.1, 0.224, 0.086),
        ):
            for fac, inc in ((1.0, 85.0), (1.05, 83.0)):
                state = r.b.geometry(fac * 616.9, fac * k, r1, r2, inc)
                ref, p, f, _ = r.vector(np.array([state]), "577")
                self.assertAlmostEqual(
                    f[0],
                    0.6 * ((1 + k / 616.9) * r1**2 + (1 + 616.9 / k) * r2**2),
                    places=11,
                )
                self.assertAlmostEqual(
                    p[0],
                    r.c.transfer(616.9 / k, r1, r2, 0.25, stars=r.c.orbits.ECLIPSE)[
                        "power"
                    ],
                    places=11,
                )
                tr = r.scalar(state, 1.0, "577")
                self.assertAlmostEqual(
                    gap.distance(-ref[0], p[0], f[0]), -ref[0] + tr["rate"], places=10
                )

    def test_archived_fixed_inputs(self):
        for prep in r.PREPS:
            self.assertTrue(r.same(r.simulator.evaluate(prep, r.CASE)[0], prep))
        self.assertEqual(r.P, r.b.P)
        self.assertIsNone(r.b.interval(r.ELEVEN))
        self.assertEqual(r.c.orbits.ECLIPSE, ("577", "secondary"))
