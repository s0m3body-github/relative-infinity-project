import unittest
from math import sqrt


class MaterialChannels(unittest.TestCase):
    def test_projection_is_phase_covariant_and_bounded(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            rules,
        )

        overlaps = [0.4, -0.3]
        hidden = [0.2 + 0.1j, -0.1j]
        phases = [1j, 1]
        z = rules.scalar_projection(overlaps, hidden, phases)
        self.assertAlmostEqual(z, 0.4j * hidden[0] - 0.3 * hidden[1])
        self.assertLessEqual(abs(z), sqrt(sum(abs(v) ** 2 for v in hidden)))
        self.assertAlmostEqual(
            z, rules.scalar_projection([-0.4, -0.3], [-hidden[0], hidden[1]], phases)
        )

    def test_reciprocal_cayley_conserves_flux_and_reverses(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            rules,
        )

        coupling = [[0.5, -0.4, 0.15], [0.3, 0.24, -0.2]]
        visible = [0.11 + 0.23j, -0.08j]
        hidden = [0.15j, 0.23, -0.04 + 0.03j]

        def norm(v):
            return sum(abs(z) ** 2 for z in v)

        b, h = rules.cayley_pair(visible, hidden, coupling, 0.7)
        self.assertAlmostEqual(norm(b) + norm(h), norm(visible) + norm(hidden))
        p, q = rules.cayley_pair(b, h, coupling, -0.7)
        for actual, expected in zip(p + q, visible + hidden, strict=True):
            self.assertAlmostEqual(actual, expected)
        b, _ = rules.cayley_pair([0], [1], [[1]], 2)
        self.assertAlmostEqual(b[0], 1j)

    def test_quadrupole_born_detector_at_zero_and_finite_transfer(self):
        from quantum.electron_current.collision_light.readout import spherical_bessel
        from math import pi

        self.assertAlmostEqual(spherical_bessel(2, 1e-4) / 1e-8, 1 / 15, places=9)
        self.assertAlmostEqual(spherical_bessel(2, pi), 3 / pi**2)
        self.assertAlmostEqual(spherical_bessel(2, -1), spherical_bessel(2, 1))
        with self.assertRaises(ValueError):
            spherical_bessel(3, 1)

    def test_scalar_rotation_closes_with_initially_empty_channels(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            rules,
        )

        visible, hidden = [0.17j, 0.2], [-0.13j, 0.12]
        c = [0.4j, -0.24]
        h = 0.46 + 0.2j
        b, u, dark = rules.scalar_pair(visible, hidden, c, h, 0.8)
        self.assertAlmostEqual(
            sum(abs(v) ** 2 for v in b + u + list(dark)),
            sum(abs(v) ** 2 for v in visible + hidden),
        )
        gauge = rules.scalar_pair(
            visible, [-hidden[0], hidden[1]], [-c[0], c[1]], h, 0.8
        )
        self.assertEqual(gauge, (b, [-u[0], u[1]], dark))

    def test_published_ratios_and_countervailing_reference_residuals(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
            model,
        )
        from quantum.electron_current.collision_light import records

        ratios = measurements.williams_ratios("s-over-p")
        r = next(p for p in ratios["comparison"]["points"] if p["setting"] == "100 deg")
        self.assertEqual(
            (r["observed"], r["observed_se"], r["standard"]), (1.78, 0.12, 1.73)
        )
        self.assertAlmostEqual(r["hajduch"], 1.32113, places=5)
        profile = measurements.williams_ratios("p-over-total")
        self.assertEqual(profile["standard"]["metrics"]["within_two"], 9)
        self.assertTrue(measurements.printed_inside(0.00118, 0.00131, 0.000065))
        optical = next(
            r
            for r in records.rows(model.HERE.parent / "channel_transfer/orbitals.csv")
            if r["angle_deg"] == "100"
        )
        self.assertLess(float(optical["cco_s"]) / float(optical["cco_p"]), 1.0)
        self.assertAlmostEqual(
            float(optical["cco_s"]) + float(optical["cco_p"]), 0.00553
        )
        pecs = next(
            r
            for r in records.rows(model.DATA / "pecs54_n2.csv")
            if r["angle_deg"] == "100"
        )
        self.assertLess(
            float(pecs["2s_line_high"]) + float(pecs["2p_line_high"]), 0.00601 - 0.00059
        )

    def test_two_calibrations_and_energy_exclusions(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
            model,
        )
        from quantum.electron_current.collision_light import readout

        for n, roots in ((34, 23), (36, 22)):
            fit = readout.archive(model.DATA / f"fit{n}.json")
            self.assertTrue(all(r["slope"] < 0 for r in fit["coulomb"]["roots"]))
            self.assertEqual(
                sum(
                    r["observed"] is not None for r in fit["reversed-coulomb"]["roots"]
                ),
                roots,
            )
            self.assertEqual(
                sum(r["observed"] is not None for r in fit["uniform"]["roots"]), 13
            )
            with self.assertRaises(ValueError):
                measurements.calibration(n, "coulomb", "historical")
            bound = readout.archive(model.DATA / f"bounds{n}.json")
            for kind in ("coulomb", "uniform"):
                self.assertEqual(bound[kind]["common_outer_strengths"], [])
        raw = readout.archive(model.DATA / "fit34.json")["coulomb"]
        run = model.wave_model(34, "coulomb", raw["joint"])
        for r, v in zip(raw["roots"], raw["fitted_predictions"], strict=True):
            self.assertAlmostEqual(
                v,
                readout.intensities(run, 100, r["angle_deg"])["excitation"],
                places=10,
            )

    def test_n3_detector_matches_earlier_channels_and_integrated_readings(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            model,
            n3,
            measurements,
        )
        from quantum.electron_current.collision_light import readout

        for n in (34, 36):
            raw = n3.detector(n, "raw", 0.0, 10)
            old = readout.intensities(model.collision(n), 54.4, 10)
            self.assertAlmostEqual(raw["2s"], old["two_s"], places=8)
            self.assertAlmostEqual(raw["2p"], old["two_p"], places=8)
        g = measurements.calibration(34, "coulomb")
        low = n3.totals(34, "coulomb", g, 144)
        high = n3.totals(34, "coulomb", g, 224)
        for k in high:
            self.assertAlmostEqual(low[k], high[k], places=10)
        self.assertAlmostEqual(high["3d"], 0.0519706618, places=9)
        for kind, npass in (("raw", 2), ("uniform", 1), ("coulomb", 3)):
            self.assertEqual(
                measurements.report(kind, total=True)["metrics"]["within_two"], npass
            )
        angles = measurements.report("coulomb")
        self.assertEqual(
            (
                angles["metrics"]["within_two"],
                angles["standard"]["metrics"]["within_two"],
            ),
            (16, 17),
        )
        self.assertTrue(angles["common_scale"]["hajduch"]["2"]["feasible"])
        self.assertGreater(angles["common_scale"]["hajduch"]["2"]["lower"], 1.03)

    def test_allowed_orbital_split_at_100_degrees(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            diagnosis,
        )

        r = next(r for r in diagnosis.result() if r["angle"] == 100)
        t = r["alternatives"]["material"]
        self.assertAlmostEqual(r["allowed_marginals"]["two_s"][0], 0.003286141732)
        self.assertLess(t["two_s"], r["allowed_marginals"]["two_s"][0])
        self.assertLess(r["allowed_marginals"]["two_p"][0], t["two_p"])
        self.assertGreater(r["allowed_marginals"]["two_p"][1], t["two_p"])
        self.assertGreater(r["allowed_s_at_material_p"][0] / t["two_s"], 1.38)

    def test_minimum_change_in_resolved_detector_amplitudes(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            diagnosis,
        )

        # On the correct ray only a radial change is required.
        distance, s, p = diagnosis.minimum_change(1.0, 1.0, 8.0, 0.0, 1.0, 0.0)
        self.assertAlmostEqual(distance, sqrt(2))
        self.assertAlmostEqual(s, 4)
        self.assertAlmostEqual(p, 4)
        self.assertAlmostEqual(
            diagnosis.minimum_change(2.0, 2.0, 4.0, 0.1, 1.0, 0.1)[0], 0.0
        )
        row = next(r for r in diagnosis.result() if r["angle"] == 100)
        self.assertGreater(row["minimum_relative_amplitude_change"], 0.10)
