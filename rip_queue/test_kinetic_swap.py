"""When paths exchange completely, only the sum of the two phases is observable."""

import unittest
import numpy as np
from . import kinetic_swap as ks


class Swap(unittest.TestCase):
    def test_global_strength(self):
        rates = np.zeros(1152)
        rates[576 + 120] = 0.04
        self.assertEqual(ks.strength(rates, 1, 120), 0.04)

    def test_equalized(self):
        r = np.random.default_rng(42)
        phi = r.uniform(-6.0, 6.0, (32, 2))
        radii = np.array([1.5, 3.5])
        new = ks.common(phi, radii)
        np.testing.assert_allclose(new[:, 0] / 1.5, new[:, 1] / 3.5, atol=1e-14)
        np.testing.assert_allclose(new.sum(-1), phi.sum(-1), atol=1e-14)
        for a, same in ((np.pi / 2, True), (np.pi / 4, False)):
            m = ks.kp.ds.dl.junction(a, 1)

            def z(v):
                d = np.exp(1j * v)
                return d[..., None] * m * d[..., None, :]

            self.assertEqual(bool(np.allclose(z(phi), z(new), atol=1e-13)), same)

    def test_archived_control(self):
        import json

        p = ks.ds.sw.RECORD.with_name("hydrogen-kinetic-swap.json")
        if not p.exists():
            self.skipTest("Needs archived swap control")
        c = json.loads(p.read_bytes())
        a = json.loads(p.with_name("hydrogen-kinetic-transfer.json").read_bytes())
        i = str(c["winner"])
        self.assertEqual(c["strength"], a["specs"][i][-1])
        for n in (34, 36):
            b = c["examples"][f"{n}-54.4"]
            np.testing.assert_allclose(
                b["counts"],
                a["results"][i]["beams"][f"{n}-54.4"]["counts"],
                atol=2e-9,
                rtol=0.0,
            )
            self.assertGreater(b["controls"]["off"]["max_count_error"], 0.001)
        for t in c["examples"].values():
            self.assertLess(t["controls"]["equalized"]["max_count_error"], 1e-10)
            self.assertGreater(max(abs(np.array(t["phase"]) - t["common"])), 0.1)
