"""Reproduce the two-angle examples without the sweep detector."""

import unittest

import numpy as np

from . import dual_audit as da


class Audit(unittest.TestCase):
    def test_stationary_solve(self):
        for i, j in [(316, 473), (695, 515), (49, 360)]:
            pair = da.ds.dl.PAIRS[i]
            for e in [50, 54.4, 100]:
                z = da.ds.flight(pair, e)[1][j]
                r = np.array(
                    [[[0.31, 0.86], [0.0001, 0.998]], [[1.0, 1.0], [0.99999, 0.999999]]]
                )
                x = np.array(
                    [[[0.2j, 0.008], [0.2, 0.3j]], [[0.3j, 0.04], [0.7, 0.1j]]]
                )
                a = da.direct(z, r, x)
                b = (da.ds.dl.response(r, z) @ x[..., None])[..., 0]
                np.testing.assert_allclose(a, b, rtol=0.0, atol=1e-10)

    def test_detector(self):
        if not da.ds.sw.LOCAL.is_dir():
            self.skipTest("Needs stored packets")
        m = da.ds.sw.Model(da.ds.sw.LOCAL)
        row = da.replay(m, None, "34-54.4", 316, 473, 0.015141310482185647)
        self.assertLess(row["detector_error"], 2e-9)
        self.assertLess(row["flux_defect"], 2e-10)
        self.assertEqual(len(row["signed"]), 106)
        self.assertEqual(len(row["third"]["prediction"]), 20)
        self.assertNotEqual(row["without_low"], row["prediction"][68])

    def test_unverified_partial_results(self):
        import tempfile
        from pathlib import Path

        with (
            tempfile.TemporaryDirectory() as path,
            self.assertRaises((ValueError, FileNotFoundError)),
        ):
            da.load(Path(path), None)

    def test_return_energy(self):
        for i, j in [(51, 519), (316, 473), (742, 495)]:
            pair = da.ds.dl.PAIRS[i]
            self.assertLess(da.distance(pair, 2 * da.ds.es.HARTREE)[j], 1e-12)
            self.assertGreater(da.distance(pair, 54.4)[j], 0.001)

    def test_two_spin_baselines(self):
        raw = {"ion": np.full((113, 2), 0.1).tolist()}
        packet = {
            "orbitals": np.array([[0, 0, 1.0]]),
            "labels": np.array([[0, 1]]),
            "start": np.sqrt(np.array([[0.10000006], [0.1]])),
        }
        e = 147
        row = {
            "147": {
                "rev": 0.1,
                "rev_error": 0.02,
                "combined": 0.1,
                "combined_plus": 0.02,
                "combined_minus": 0.02,
            }
        }
        b = da.spin_comparison(e, {1: packet}, {1: np.zeros((1, 2, 1))}, raw, row)
        self.assertAlmostEqual(b["increment"]["asymmetry"], 0)
        self.assertGreater(b["packet"]["asymmetry"], 0.0)
        self.assertLess(b["difference"], 1e-8)
        self.assertAlmostEqual(b["baseline_change"], 6e-8, places=12)

    def test_signed_receipt_and_widths(self):
        import json

        p = da.sw.RECORD.with_name("hydrogen-dual.json")
        if not p.is_file():
            self.skipTest("Needs archived node runs")
        x = json.loads(p.read_bytes())
        c = x["search"]["coupled"]
        self.assertEqual(len(c["on"]["joint"]), 8)
        self.assertEqual(len(c["on"]["joint_controls"]), 6)
        self.assertEqual(c["on"]["joint_resonance"], 8)
        self.assertEqual(c["grid"]["gate"], 0)
        self.assertEqual(c["grid"]["size"], 41904000)
        for t in x["bounds"].values():
            self.assertEqual(t["remaining"], 0)
        vs = [x["replays"][str(i)] for i in c["on"]["joint"]]
        for w, expected in [("0.01", 1), ("0.025", 0)]:
            count = 0
            for v in vs:
                ok = True
                for n in ("34", "36"):
                    z = v["widths"][n + "-" + w]
                    b = v["beams"][n + "-54.4"]
                    a = da.ea.fold(
                        np.array(z["left"]), np.array(b["counts"]), np.array(z["right"])
                    )
                    y = a[:, 0] / a[:, 1]
                    np.testing.assert_allclose(
                        y, z["folded"]["prediction"], atol=1e-12, rtol=0.0
                    )
                    ok = ok and da.dt.hits(y[da.ds.HOT])
                count += int(ok)
            self.assertEqual(count, expected)
