"""Physical checks for propagation in the full outgoing basis."""

import unittest
import numpy as np
from . import resolved_paths as rp


class Resolved(unittest.TestCase):
    def test_return_is_reciprocal_and_conserves_flux(self):
        phases = np.array([0.3, 1.1, 2.4, 0.0])
        u = np.array([0.6, 0.2, -0.5, 0.3])
        u /= np.linalg.norm(u)
        a = np.array([0.7, 0.5, 0.2, 0.4])
        d = np.diag(np.exp(1j * phases))
        z = d @ (np.eye(4) - 2 * np.outer(u, u)) @ d
        r = np.diag((1 - a) / (1 + a))
        t = np.sqrt(np.eye(4) - r @ r)
        expected = r - t @ z @ np.linalg.solve(np.eye(4) - r @ z, t)
        f = np.eye(4) + rp.return_delta(np.eye(4), a, phases, u)
        np.testing.assert_allclose(f, expected, atol=2e-14)
        np.testing.assert_allclose(f, f.T, atol=2e-14)
        np.testing.assert_allclose(f.conj().T @ f, np.eye(4), atol=2e-14)
        shift = np.array([0.4, -0.4, 0, 0])
        self.assertGreater(
            np.linalg.norm(
                f - np.eye(4) - rp.return_delta(np.eye(4), a, phases + shift, u)
            ),
            0.1,
        )
        np.testing.assert_array_equal(rp.return_delta(np.eye(4), 0 * a, phases, u), 0)
        np.testing.assert_allclose(
            1 + rp.return_delta(np.ones(4), a, phases, 0 * u),
            rp.ds.es.factor(np.exp(2j * phases), np.diag(r)),
            atol=1e-14,
        )

    def test_orientation(self):
        w = dict(
            energy=rp.ds.es.HARTREE,
            labels=np.array([[0, 2], [1, 1], [1, 3], [2, 2]]),
            orbitals=np.array([[0, 0, -0.5], [1, 0, -0.125], [0, 2, 0.375]]),
        )
        p, sign = rp.channels(w, 2)
        np.testing.assert_allclose(p, rp.kp.momentum([1, 0.625, 0.625, 0.125]))
        np.testing.assert_array_equal(sign, [1, 1, -1, 1])
        w["energy"] = rp.ds.es.HARTREE * 0.8
        with self.assertRaises(ValueError):
            rp.channels(w, 2)

    def test_detector(self):
        ds = rp.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 34, 54.4)
        t = rp.Profile(d, ds.es.SHAPES[19])
        z = t.predict(rp.IDS, np.zeros(len(rp.IDS)))
        np.testing.assert_allclose(
            z,
            ds.Profile(d, ds.dl.PAIRS[0]).predict(rp.IDS, np.zeros(len(rp.IDS))),
            rtol=0,
            atol=1e-12,
        )
        rate = np.full(len(rp.IDS), 0.3)
        y = t.predict(rp.IDS, rate)
        self.assertLess(t.max_defect, 1e-9)
        self.assertGreater(abs(y[rp.RESOLVED] - y[~rp.RESOLVED]).max(), 1e-4)
        self.assertGreater(np.ptp(y[:, 54]), 1e-5)
        self.assertGreater(np.ptp(y[:, 87]), 1e-5)
        with self.assertRaises(ValueError):
            t.predict(rp.IDS, -rate)
