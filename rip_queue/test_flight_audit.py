"""Dense open-channel solution and readout with explicit orthogonal records."""

import unittest
import numpy as np
from . import flight_audit as fa


class Audit(unittest.TestCase):
    def test_scatter(self):
        ds = fa.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        ids = np.array([103, 139, 145, 176, 178, 180, 185, 191])
        rates = np.geomspace(0.0001, 200, len(ids))
        p = fa.rp.Profile(d, fa.rp.SHAPES[19])
        a, phi, u = p.inputs(ids, rates)
        v = fa.fm.speed(p.wave[1] / fa.rp.SHAPES[19].radius)
        length = (
            fa.rp.SHAPES[19].radius
            * np.where(fa.rp.ARC[ids], np.pi, 1.0)[:, None, None, None]
        )
        x, z = fa.fm.flight(
            p.b, a, phi, u, np.exp(-length / (2 * 128 * np.where(v == 0, 1.0, v)))
        )
        for h, (law, rate) in enumerate(zip(ids, rates, strict=True)):
            delta, release, err = fa.scatter(d.packets, 19, law, rate, 128, 0.0)
            self.assertLess(err, 1e-8)
            for k, j in enumerate(d.packets):
                n = delta[j].shape[-1]
                np.testing.assert_allclose(
                    delta[j][0], x[h, k, :, :n], rtol=0, atol=2e-10
                )
                np.testing.assert_allclose(
                    release[j], z[h, k, :, :n], rtol=0, atol=2e-10
                )

    def test_release_projection(self):
        ds = fa.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        one = {"labels": np.array([[2, 1]]), "start": np.zeros((2, 1))}
        idx = np.flatnonzero(one["labels"][:, 0] == 2)[0]
        var = np.zeros_like(one["start"].real)
        var[0, idx] = 0.5
        a = fa.released_third(34, {1: one}, {1: var})
        direct = fa.ar.third_sweep.packets()["34"]["direct"]
        expected = 3 * np.pi / direct["ki"] ** 2 * 0.125
        for r, v in zip(fa.ar.third_debit.readings(), a, strict=True):
            if r["orbital"] != "3s":
                self.assertEqual(v, 0.0)
            elif "angle_deg" in r:
                self.assertAlmostEqual(
                    v,
                    expected
                    * 3
                    / (4 * np.pi)
                    * np.cos(np.radians(r["angle_deg"])) ** 2,
                )
            else:
                self.assertAlmostEqual(v, expected)
