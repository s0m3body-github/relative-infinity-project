"""Cross-check energy-changing detector maps against direct amplitudes."""

import unittest
from pathlib import Path
import numpy as np
from . import kinetic_score as ks

kp = ks.kp
ds = kp.ds


class Score(unittest.TestCase):
    def test_detector(self):
        extra = Path("build/brain-compute/kinetic-1214/extra")
        if not (extra / ds.sw.ar.a.name(34, 54.39, 16)).exists():
            self.skipTest("Needs extra waves")
        for e in (54.39, 54.425):
            det = ks.Offset(extra, 34, e)
            pair = ds.dl.PAIRS[316]
            p = kp.Profile(det, pair)
            ids = np.array([1, 41, 134, 417, 442, 491, 554])
            delta = p.change(ids, np.linspace(0.1, 3, len(ids)))[0]
            direct = ks.pool.Readout(34, e, det.run, det.packets, det.d)
            results = np.array([direct.counts(p.expand(v)) for v in delta])
            np.testing.assert_allclose(p.counts(delta), results, rtol=0.0, atol=2e-9)

    def test_gate(self):
        rows = ds.rows()["54.4"]
        y = np.array([q["reference"] for q in rows])
        self.assertEqual(ks.gate(y[None])[0], 15)
        y[96] = 0.1 * y[99]
        self.assertEqual(ks.gate(y[None])[0], 14)
