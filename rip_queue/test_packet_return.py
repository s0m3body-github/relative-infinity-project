"""Experimental guardrails for a reciprocal, signed hydrogen response."""

import unittest
import numpy as np
from . import packet_return as pr


class Port(unittest.TestCase):
    def setUp(self):
        self.b = np.array([0.6, 0.48j, -0.64])
        self.raw = np.array([0.1 + 0.8j, -0.3j, 0.7 - 0.14j])
        self.angle = np.array([1.0, -1.0, 1.0])
        self.momentum = np.array([1.62, 1.3, 0.51])
        self.groups = np.arange(3)

    def test_isometry_including_complex_signs_and_degenerate_labels(self):
        for i in [0, 1, 2]:
            source = np.array([0, 1, 2, 2])
            x = np.array([-1, 1j, 0.6j, -0.8])
            phi = 3.2 * self.momentum
            result = pr.direct(self.b, self.raw, self.angle, phi, self.groups, i, 17.0)
            moved = pr.direct(
                x * self.b[source],
                x * self.raw[source],
                self.angle[source],
                phi[source],
                self.groups[source],
                i,
                17.0,
            )
            np.testing.assert_allclose(moved, x * result[source], atol=2e-14, rtol=0)
            self.assertAlmostEqual(np.linalg.norm(self.b), np.linalg.norm(result))

    def test_zero_coupling_and_resonant_dark_exit(self):
        raw = self.raw.copy()
        raw[1] = 0
        for strength in [0.0, 1.0, 1.0e-12]:
            value = pr.direct(
                self.b, raw, self.angle, np.zeros(3), self.groups, 1, strength
            )
            self.assertEqual(value[1], self.b[1])
            self.assertAlmostEqual(np.linalg.norm(value), 1.0)
            if not strength:
                np.testing.assert_array_equal(value, self.b)

    def test_full_reciprocity_and_incident_column(self):
        rng = np.random.default_rng(413)
        a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        v = np.linalg.qr(a)[0]
        s = v @ v.T
        for i in range(3):
            u = np.eye(4, dtype=complex)

            def port(b):
                return pr.direct(
                    b, self.raw, self.angle, self.momentum, self.groups, i, 3.0
                )

            u[1:, 1:] = np.stack([port(e) for e in np.eye(3)], axis=1)
            y = u @ s @ u.T
            np.testing.assert_allclose(y, y.T, atol=2e-14)
            np.testing.assert_allclose(y.conj().T @ y, np.eye(4), atol=2e-14)
            np.testing.assert_allclose(y[1:, 0], port(s[1:, 0]), atol=2e-14)

    def test_analytic_solution_against_dense_block(self):
        for mode in range(3):
            for groups in [np.arange(3), np.zeros(3, dtype=int), np.array([0, 1, 1])]:
                for strength in [0.0, 0.0625, 16.0, 128.0]:
                    phase = self.momentum * 1.43
                    actual = pr.fast(
                        self.b, self.raw, self.angle, phase, groups, mode, strength
                    )
                    expected = pr.direct(
                        self.b, self.raw, self.angle, phase, groups, mode, strength
                    )
                    np.testing.assert_allclose(actual, expected, rtol=0, atol=1.0e-12)

    def test_batch_against_the_independent_port(self):
        from . import packet_batch as pc
        from . import interval_audit as h

        waves = h.p.fa.pool.pb.packets(h.LIVE, h.EXTRA, 34, 54.4, h.p.fa.pool.WIDE)
        waves = {j: waves[j] for j in (1, 5, 16)}
        bank = pc.Bank(waves, [0, 137])
        ids = np.arange(len(pr.LAWS))
        rates = np.exp2(np.linspace(-16.0, 8.0, len(ids)))
        x = bank.change(np.ones_like(ids), ids, rates)
        for i, k in enumerate(ids):
            delta, _ = pr.scatter(waves, 137, k, rates[i])
            np.testing.assert_allclose(
                x[i],
                np.concatenate([a[0, :, 1:] for a in delta.values()], axis=-1),
                atol=2e-10,
                rtol=0.0,
            )

    def test_detector_including_magnetic_and_third_shell_counts(self):
        from . import packet_study as study

        m = study.h.p.ds.sw.Model(study.h.LIVE)
        for key in ("34-100", "36-54.4", "12-16.5"):
            d = study.detector(m, key)
            bank = study.Bank(d.packets, [42])
            read = study.Readout(bank, d)
            delta, rel = pr.scatter(d.packets, 42, 71, 16.0)
            z = bank.change([0], [71], [16.0])
            check = read.counts(z[:, :, read.keep])[0]
            np.testing.assert_allclose(
                check, d.counts(delta, rel), atol=2e-11, rtol=0.0
            )
            if key == "36-54.4":
                r = study.Third(bank, 36)(z)
                ref = study.h.p.fa.ar.third_shell(36, d.packets, delta)["prediction"]
                np.testing.assert_allclose(r[0], ref, atol=2e-11, rtol=0.0)

    def test_supply_reciprocity_and_complex_embedding(self):
        from . import packet_supply as donor

        rng = np.random.default_rng(128)
        u = np.linalg.qr(rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5)))[0]
        s = u @ u.T
        o = 1j * u @ rng.normal(size=5)
        v = donor.projector(o, 1.37, 2.8)
        updated = v @ s
        np.testing.assert_allclose(updated, updated.T, atol=3e-14)
        np.testing.assert_allclose(updated.conj().T @ updated, np.eye(5), atol=3e-14)
        e = np.linalg.qr(rng.normal(size=(7, 5)) + 1j * rng.normal(size=(7, 5)))[0]
        np.testing.assert_allclose(
            donor.projector(e @ o, 1.37, 2.8) @ e, e @ v, atol=3e-14
        )

    def test_ground_supply_uses_the_same_calibrated_strength(self):
        from . import packet_supply as donor, interval_audit as h

        waves = h.p.fa.pool.pb.packets(h.LIVE, h.EXTRA, 34, 54.4, h.p.fa.pool.WIDE)
        waves = {j: waves[j] for j in (1, 5, 16)}
        bank = donor.Coupled(waves, [13, 208])
        ids = np.arange(len(pr.LAWS))
        rates = np.geomspace(2**-16, 256, len(ids))
        x = bank.change(ids % 2, ids, rates)
        ground = bank.ground.copy()
        for i, k in enumerate(ids):
            delta, _ = donor.scatter(waves, bank.ids[i % 2], k, rates[i])
            np.testing.assert_allclose(
                ground[i],
                np.stack([a[0, :, 0] for a in delta.values()], axis=-1),
                atol=2e-10,
            )
            np.testing.assert_allclose(
                x[i],
                np.concatenate([a[0, :, 1:] for a in delta.values()], axis=-1),
                atol=2e-10,
            )
