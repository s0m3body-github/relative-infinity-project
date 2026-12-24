"""Reproduce the original detector first. Check each sector without hiding failures."""

import unittest
from . import bridge_full as f


class Full(unittest.TestCase):
    def test_schedule(self):
        for k in "LH":
            self.assertEqual(
                len(
                    [
                        j
                        for j in range(1, 17)
                        if f.wavefile(k, j).parent.name == "returns"
                    ]
                ),
                10,
            )
            self.assertEqual(
                len(
                    [j for j in range(1, 17) if f.wavefile(k, j).parent.name == "waves"]
                ),
                6,
            )
            for j in [0, 17]:
                with self.assertRaises(ValueError):
                    f.wavefile(k, j)

    def test_replay(self):
        d = f.m.detector("34-p2")
        cases = f.c.read(f.cs.ROOT / "confirm.json")["tests"]
        _, r = f.score(d, cases)
        for k, t in cases.items():
            f.np.testing.assert_allclose(
                r[k]["counts"], t["scores"]["34-p2"]["counts"], rtol=0.0, atol=1.0e-9
            )
