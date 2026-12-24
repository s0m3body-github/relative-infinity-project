"""Finite reactive hydrogen source, radial symmetries and scattering controls."""

import unittest
import numpy as np
from . import finite_source as fs
from . import geometry_paths as gp


class Radial(unittest.TestCase):
    def test_poles_and_zeros(self):
        for i in [775, 337]:
            shape = fs.ts.PAIRS[i][0]
            for w in (1.0, 1 / fs.es.C):
                for sign in (0, 1):
                    self.assertAlmostEqual(
                        fs.impedance(shape, 2.0, 1, sign, w), 0.0, places=9
                    )
                self.assertAlmostEqual(
                    fs.impedance(shape, 1.9999, 1, 0, w),
                    -fs.impedance(shape, 2.0001, 1, 0, w * 1.9999 / 2.0001),
                    places=8,
                )
        with self.assertRaises(ValueError):
            fs.impedance(shape, 0.0, 0, 0, 1.0)

    def test_direct_integral_off_pole(self):
        for i in (0, 775, 1300, 1535):
            shape = fs.ts.PAIRS[i][0]
            x, u = gp.packet(shape, 40)
            p = 0.135
            for sign in (0, 1):
                ans = u @ (1 / np.tan((shape.radius + x) * p + sign * np.pi / 2))
                self.assertAlmostEqual(
                    fs.impedance(shape, p, 0, sign, 1.0), ans, places=11
                )
                self.assertAlmostEqual(
                    fs.impedance(shape, p, 0, sign, 0.0),
                    1 / np.tan(p * shape.radius + sign * np.pi / 2),
                )

    def test_paired_radius_orders(self):
        for i in (0, 100, 775, 1253, 1535):
            shape = fs.ts.PAIRS[i][0]
            for p in (0.66, 1.99958, 2.001, 2.7):
                for width in (1 / fs.es.C, 1.0):
                    for arc in (0, 1):
                        for sign in (0, 1):
                            v = [
                                fs.impedance(shape, p, arc, sign, width, n)
                                for n in (16, 32)
                            ]
                            np.testing.assert_allclose(*v, atol=2e-10, rtol=1e-10)


class Transfer(unittest.TestCase):
    def test_dense_and_reduced(self):
        for n, e in [(34, 54.4), (36, 100.0), (12, 16.5)]:
            p = fs.st.p.fa.pool.pb.packets(
                fs.st.h.LIVE, fs.st.h.EXTRA, n, e, fs.st.p.fa.pool.WIDE
            )
            p = {j: p[j] for j in (1, 5, 16)}
            for kind, ids in [
                ("two", [0, 337, 775, 1320]),
                ("supply", [0, 188, 23, 306]),
            ]:
                for width in (0.0, 1.0, 1 / fs.es.C):
                    bank = fs.bank(kind, width)(p, ids)
                    laws = np.arange(0, len(fs.laws(kind)), 5)
                    args = np.arange(len(laws)) % len(ids)
                    rates = np.geomspace(2.0**-16, 2.0**8, len(laws))
                    z = bank.change(args, laws, rates)
                    for i, (a, k, r) in enumerate(zip(args, laws, rates, strict=True)):
                        delta, _ = fs.scatter(p, kind, width, ids[a], k, r, 32)
                        np.testing.assert_allclose(
                            z[i],
                            np.concatenate(
                                [d[0, :, 1:] for d in delta.values()], axis=-1
                            ),
                            atol=3e-11,
                            rtol=0.0,
                        )
                        np.testing.assert_allclose(
                            bank.ground[i],
                            np.stack([d[0, :, 0] for d in delta.values()], axis=-1),
                            atol=3e-11,
                            rtol=0.0,
                        )
                        if not width:
                            point = (fs.ts if kind == "two" else fs.st.donor).scatter(
                                p, ids[a], k, r
                            )[0]
                            for j in point:
                                np.testing.assert_allclose(
                                    point[j], delta[j], rtol=0.0, atol=3.0e-11
                                )
