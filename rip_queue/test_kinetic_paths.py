"""Travel, energy bookkeeping and detector tests for dispersive hydrogen returns."""

import unittest
from pathlib import Path
import numpy as np
from . import kinetic_paths as kp

ds = kp.ds


class Flight(unittest.TestCase):
    def test_derivative_and_threshold(self):
        k = np.array([0.003, 0.2, 0.75, 2.0, 5.0, 15.0])
        h = 1e-7
        derivative = (kp.momentum(k + h) - kp.momentum(k - h)) / (2 * h)
        np.testing.assert_allclose(derivative, 1 / kp.velocity(k), rtol=5e-8)
        self.assertTrue(np.all(kp.velocity(k) < ds.es.C))
        self.assertEqual(kp.momentum(0.0), 0.0)
        self.assertEqual(kp.velocity(0.0), 0.0)
        with self.assertRaises(ValueError):
            kp.momentum(-0.1)

    def test_channels(self):
        w = dict(
            labels=np.array([[0, 1], [1, 1], [2, 1]]),
            orbitals=np.array([[0, 0, -0.5], [1, 0, -0.125], [0, 2, 0.375]]),
            energy=ds.es.HARTREE,
        )
        v = np.repeat(np.array([[[1.0, 0.0], [0.0, 0.6j], [0.0, 0.8]]]), 2, axis=0)
        q = kp.components(w, v)
        np.testing.assert_allclose(
            q[:6, 0],
            kp.momentum(
                np.array(
                    [
                        [1, 1],
                        [0.625, 0.625],
                        [1, 0.625],
                        [0.625, 1],
                        [0.625, 5 / 9],
                        [5 / 9, 0.625],
                    ]
                )
            ),
            atol=1e-12,
        )
        self.assertAlmostEqual(q[6, 1, 1], kp.momentum(0.36 * 0.625 + 0.64 * 0.125))
        self.assertAlmostEqual(
            q[7, 1, 1], 0.36 * kp.momentum(0.625) + 0.64 * kp.momentum(0.125)
        )
        self.assertLess(q[7, 1, 1], q[6, 1, 1])
        np.testing.assert_allclose(kp.components(w, v * np.exp(0.8j)), q)
        w["energy"] = 0.8 * ds.es.HARTREE
        with self.assertRaises(ValueError):
            kp.components(w, v)

    def test_flight_and_bounds(self):
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        pair = ds.dl.PAIRS[316]
        t = kp.Profile(d, pair)
        ids = np.arange(0, 576, 7)
        rate = np.geomspace(1e-4, 10, len(ids))
        z = t.z[ids]
        np.testing.assert_allclose(z, z.swapaxes(-1, -2), atol=1e-14)
        np.testing.assert_allclose(
            z @ z.conj().swapaxes(-1, -2),
            np.broadcast_to(np.eye(2), z.shape),
            atol=2e-14,
        )
        delta, _ = t.change(ids, rate)
        r = t.prompt(ids, rate)
        s = np.sqrt(1 - r * r)
        inside = np.linalg.solve(np.eye(2) - r[..., None] * z, (s * t.x)[..., None])
        np.testing.assert_allclose(
            delta, (r - 1) * t.x - s * (z @ inside)[..., 0], rtol=0, atol=1e-11
        )
        zero = t.predict(ids, np.zeros(len(ids)))
        np.testing.assert_allclose(
            zero, ds.Profile(d, pair).predict(ids, np.zeros(len(ids))), atol=1e-12
        )
        a, b = kp.Panel(t).enclose(
            ids, np.full(len(ids), 0.38), np.full(len(ids), 0.42)
        )
        for x in (0.38, 0.395, 0.42):
            y = t.predict(ids, np.full(len(ids), (x / (1 - x)) ** 4))
            v = np.column_stack((y[:, kp.db.ROWS], y[:, 96] / y[:, 99]))
            self.assertTrue(np.all((v >= a) & (v <= b)))
        for law in (0, 1, 2, 3, 4, 5, 6, 7):
            self.assertEqual(np.count_nonzero(kp.KIND == law), 72)
