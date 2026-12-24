"""Reconstruct selected collisions independently of the sweep and check the archive."""

import json
import unittest
from pathlib import Path
import numpy as np
from . import kinetic_audit as ka


class Rebuild(unittest.TestCase):
    def test_independent(self):
        ds = ka.ds
        if not ds.sw.LOCAL.is_dir():
            self.skipTest("Needs original packets")
        d = ds.et.search.Detector(ds.sw.LOCAL, None, 36, 54.4)
        pair = ds.dl.PAIRS[316]
        p = ka.kp.Profile(d, pair)
        for k in range(8):
            i = k * 36 + 14
            delta, defect = ka.scatter(d.packets, 316, i, 0.038)
            expected = p.expand(p.change(np.array([i]), np.array([0.038]))[0][0])
            self.assertLess(defect, 1e-10)
            for j in delta:
                np.testing.assert_allclose(delta[j], expected[j], rtol=0.0, atol=2e-11)

    def test_receipt(self):
        ds = ka.ds
        p = ds.sw.RECORD.with_name("hydrogen-kinetic.json")
        if not p.exists():
            self.skipTest("Needs remote shards")
        a = json.loads(p.read_bytes())
        self.assertEqual(a["search"]["coupled"]["on"]["joint"], [341301])
        self.assertEqual(a["search"]["independent"]["on"]["joint"], [])
        self.assertEqual(a["size"], 260554)
        for n in ("34", "36"):
            self.assertEqual(a["bounds"][n]["remaining"], 0)
            self.assertLess(a["mixtures"]["inner-" + n]["maximum"], -1e-5)
        z = a["mixtures"]["split-combined"]
        self.assertLess(max(map(abs, z["signed"])), 1.0)
        self.assertAlmostEqual(sum(w for _, w in z["weights"]), 1.0)
        self.assertEqual(len(z["signed"]), 208)

    def test_frozen_transfers(self):
        p = ka.ds.sw.RECORD.with_name("hydrogen-kinetic-transfer.json")
        if not p.exists():
            self.skipTest("Needs archived transfer")
        audit = json.loads(p.read_bytes())
        result = audit["results"]
        single = result["34461"]
        mixed = result["split-combined"]
        for n in (34, 36):
            self.assertEqual(mixed["beams"][f"{n}-54"]["priority"]["passes"], 11)
            for x in (single, mixed):
                center = x["beams"][f"{n}-54.4"]
                for w in ("0.01", "0.025", "0.05"):
                    t = x["widths"][f"{n}-{w}"]
                    counts = ka.da.ea.fold(
                        np.array(t["left"]),
                        np.array(center["counts"]),
                        np.array(t["right"]),
                    )
                    np.testing.assert_allclose(
                        counts, t["folded"]["counts"], rtol=0, atol=1e-12
                    )
                    signed = np.array(t["folded"]["signed"])
                    if x is single:
                        self.assertTrue(np.all(abs(signed[[41, 42, 43, 68]]) <= 1))
                        self.assertLess(signed[96], -1.0)
                    else:
                        self.assertLessEqual(abs(signed[96]), 1.0)
                        self.assertEqual(abs(signed[68]) <= 1, w != "0.05")
            self.assertAlmostEqual(
                single["beams"][f"{n}-54.4"]["priority"]["passes"], 47
            )
        self.assertLess(mixed["bracket"]["rev"], -2.0)
        self.assertLess(mixed["bracket"]["combined"], -2.0)
        self.assertLess(audit["errors"]["counts"], 2e-9)
