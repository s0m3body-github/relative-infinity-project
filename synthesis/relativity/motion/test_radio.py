"""The observer metric is frozen before looking at a reserved residual."""

import unittest
import numpy as np
from . import radio as m


class Metric(unittest.TestCase):
    def test_covariance(self):
        y = m.r.archive(m.r.TRAIN)
        cal = m.calibration(y)
        for key in ["day", "within"]:
            mat = cal[key]
            self.assertGreater(np.linalg.eigvalsh(mat)[0], 0)
            np.testing.assert_allclose(mat, mat.conj().T)
        self.assertEqual(len(cal["keys"]), 22)
        with self.assertRaises(ValueError):
            m.reduce([])

    def test_reserved(self):
        cal = m.calibration(m.r.archive(m.r.TRAIN))
        y = m.r.archive(m.r.HOLD)
        exact = m.score(y, y.z, cal, True)
        self.assertEqual((exact["n"], exact["new"]), (10774, 1075))
        self.assertEqual(exact["day"], 0.0)
        self.assertAlmostEqual(exact["phase"], 0.0)
        self.assertEqual(exact["omit"]["JC-SM"]["n"], 8081)
        self.assertGreater(exact["opposite"], 0)
        z = y.z.conj()
        other = m.score(y, z, cal, True)
        self.assertAlmostEqual(other["day"], exact["opposite"])
        self.assertAlmostEqual(other["day"], sum(other["bins"].values()) / 10774)
        self.assertAlmostEqual(other["raw"], m.c.measure(z, y, False)["mse"])
        # Common station phases must cancel even for a time-dependent station error.
        angles = dict(zip(sorted(set(y.t1 + y.t2)), range(1, 10)))
        phase = np.array([angles[a] - angles[b] for a, b in zip(y.t1, y.t2)]) * y.time
        rotate = m.score(y, z * np.exp(1j * phase), cal, False)
        self.assertAlmostEqual(other["day"], rotate["day"])
