import unittest


class PromptLight(unittest.TestCase):
    def test_alignment_and_directional_count(self):
        from quantum.electron_current.collision_light.response.prompt_light import (
            emission,
        )

        for populations in ((1.0, 1.0), (1.0, 0.0), (0.0, 1.0)):
            zero, one = populations
            pol, side = emission.direct(zero, one, 1 / 3)
            self.assertAlmostEqual(side * (1 - pol / 3), zero + 2 * one)
        self.assertAlmostEqual(emission.direct(1, 0, 1 / 3)[0], 3 / 7)
        self.assertAlmostEqual(emission.direct(0, 1, 1 / 3)[0], -3 / 11)
        self.assertAlmostEqual(emission.direct(1, 1, 0.7)[1], 3)
        self.assertAlmostEqual(emission.retention(lifetime_ns=0.0), 1)
        self.assertAlmostEqual(
            emission.retention(fine_MHz=1.0e12, hyper_MHz=(0.0, 0.0)), 1 / 3
        )
        self.assertTrue(0.32 < emission.retention() < 1 / 3)

    def test_cash_out_each_photon_once(self):
        from quantum.electron_current.collision_light.response.prompt_light import (
            emission,
        )

        self.assertAlmostEqual(emission.count_ratio(1.0, 2.0, 0.0), 0.5)
        self.assertAlmostEqual(emission.count_ratio(1.0, 2.0, -0.3), 1 / 2.2)
        direct, cascade = emission.prompt_parts(2.45, 0.02)
        self.assertAlmostEqual(direct + cascade, 2.5)
        self.assertAlmostEqual(cascade, 0.05)

    def test_radiative_paths_and_absolute_scale_feasibility(self):
        from quantum.electron_current.collision_light.response.prompt_light import (
            cascade,
            scale,
        )

        for n in range(3, 10):
            for l in range(n):
                ground, metastable, prompt = cascade.destinations(n, l)
                self.assertAlmostEqual(ground + metastable + prompt, 1)
                self.assertGreaterEqual(min(ground, metastable, prompt), 0)
        self.assertAlmostEqual(cascade.destinations(3, 0)[2], 1)
        self.assertAlmostEqual(cascade.destinations(3, 2)[2], 1)
        self.assertAlmostEqual(cascade.destinations(3, 1)[1], 0.118335, places=5)
        conflict = scale.compatibility()
        self.assertGreater(conflict["gap"], 0)
        self.assertGreater(conflict["minimum_width_multiplier"], 1)
        self.assertAlmostEqual(
            (2.79 - conflict["minimax_value"]) / 0.24,
            conflict["minimum_width_multiplier"],
        )
        self.assertAlmostEqual(
            (conflict["minimax_value"] - conflict["james"])
            / (0.10 * conflict["james"]),
            conflict["minimum_width_multiplier"],
        )

    def test_one_gain_and_the_required_angular_transfer(self):
        from quantum.electron_current.collision_light.response.prompt_light import (
            diagnosis,
        )

        q = diagnosis.bounds(34)
        self.assertLess(q["p_gain_all_light"][0], q["p_gain_all_light"][1])
        self.assertLess(q["p_gain_all_light"][1], 1)
        self.assertLess(q["preferred_upper_with_aligned_shape"], 2.55)
        self.assertGreater(q["alternate_upper_with_aligned_shape"], 2.55)
        self.assertLess(q["angle_ratio_gain"][1], q["p_gain_all_light"][0])
        self.assertGreater(q["angle_sum_gain"][0], 1)
        for gain in q["p_gain_all_light"]:
            p = gain * q["original_p"]
            lo, hi = diagnosis.s_at_p(p, q["sum_interval"], q["ratio_interval"])
            self.assertLess(lo, hi)
            for s in (lo, hi):
                self.assertGreaterEqual(s + p, q["sum_interval"][0] - 1.0e-14)
                self.assertLessEqual(s / p, q["ratio_interval"][1] + 1.0e-14)
            self.assertGreater(lo, 1.35 * q["original_s"])

    def test_complementary_angle_supply(self):
        from cmath import exp
        from quantum.electron_current.collision_light.response.prompt_light import (
            diagnosis,
        )

        for phase in (0.0, 0.67, 1.9, 3.14):
            even = 0.36 + 0.23j
            odd = (-0.44 + 0.09j) * exp(1j * phase)
            self.assertAlmostEqual(
                abs(even + odd) ** 2 + abs(even - odd) ** 2,
                2 * (abs(even) ** 2 + abs(odd) ** 2),
            )
        for n in (34, 36):
            pair = diagnosis.bounds(n)["pair"]
            self.assertLess(pair["finite_sum"], pair["minimum_measured_sum"])
            self.assertLess(pair["finite_s"], pair["minimum_measured_s"])
            self.assertTrue(
                all(
                    row["reference_in_sum_interval"]
                    and row["reference_in_ratio_interval"]
                    for row in pair["angles"]
                )
            )

    def test_finite_emission_deadline(self):
        from math import exp
        from quantum.electron_current.collision_light.response.prompt_light import (
            emission,
        )

        exact = emission.retention(gate_lifetimes=None)
        for limit in (2, 8, 24):
            finite = emission.retention(gate_lifetimes=limit)
            self.assertLessEqual(abs(finite - exact), 1.5 * exp(-limit))
            for q in ((1.0, 0.0), (0.3, 1.0), (1.0, 1.0)):
                self.assertLessEqual(
                    abs(emission.direct(*q, finite)[0] - emission.direct(*q, exact)[0]),
                    4 * exp(-limit),
                )

    def test_projected_and_direct_positive_intensities_agree(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.prompt_light import (
            detector,
        )
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
            n3,
        )
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            quench,
        )

        for n in (34, 36):
            g = measurements.calibration(n, "mixed")
            direct = readout.archive(detector.DATA / f"direct-check{n}.json")
            for e in (50, 54.4, 55, 100, 200):
                finite = detector.populations(n, "mixed", g, e)
                for k, values in finite.items():
                    for v, ref in zip(values, direct[str(e)][k], strict=True):
                        self.assertGreater(v, 0)
                        self.assertLess(abs(v - ref), 5.0e-8)
                source = (
                    n3.totals(n, "mixed", g)
                    if e == 54.4
                    else (
                        quench.orbitals(n, "mixed", g, e)["integrated"]
                        if e in (55, 100, 200)
                        else {}
                    )
                )
                for k, v in source.items():
                    self.assertAlmostEqual(
                        detector.total(detector.populations(n, "mixed", g, e, 224)[k]),
                        v,
                        places=11,
                    )

    def test_registered_counts_and_different_absolute_scales(self):
        from quantum.electron_current.collision_light.response.prompt_light import (
            study,
            figures,
        )
        from simulator.evidence import evaluate

        for case in study.CASES:
            (r,) = evaluate(case=case)
            is_scale = case == study.OPTICAL
            self.assertEqual(
                (r["status"], r["standard"]["status"]),
                ("GAP", "PASS") if is_scale else ("PASS", "GAP"),
            )
            if is_scale:
                self.assertIsNone(r["comparison"]["points"][0]["observed_se"])
                self.assertGreater(r["absolute_calibration"]["alternate_scale_gap"], 0)
                continue
            for p in r["comparison"]["points"]:
                self.assertLessEqual(p["acceptance_lower"], p["hajduch"])
                self.assertLessEqual(p["hajduch"], p["acceptance_upper"])
            if case == study.POLARIZATION:
                for p in r["comparison"]["points"]:
                    self.assertFalse(
                        p["acceptance_lower"] <= p["instant"] <= p["acceptance_upper"]
                    )
            if case == study.CCC_RATIO:
                self.assertEqual(
                    r["comparison"]["points"][0]["polarization_energies"], [50, 60]
                )
                self.assertEqual(len(figures.observations("ratio")), 3)

    def test_jpl_holdout_and_signed_transfer(self):
        from quantum.electron_current.collision_light.response.prompt_light import later

        r = later.report("ccc")
        points = r["comparison"]["points"]
        self.assertEqual([p["energy"] for p in points], [50, 100, 200])
        self.assertEqual(points[0]["ccc_bracket"], [35.0, 54.4])
        self.assertIsNone(points[-1]["observed_se"])
        self.assertLess(points[-1]["hajduch"], points[-1]["acceptance_lower"])
        self.assertGreater(
            points[-1]["required_axial_fraction"][0], points[-1]["axial_fraction"]
        )
        self.assertLess(
            points[1]["allowed_isotropic_fraction"][1],
            points[2]["allowed_isotropic_fraction"][0],
        )
        for p in points[:2]:
            self.assertLessEqual(p["acceptance_lower"], p["standard"])
            self.assertLessEqual(p["standard"], p["acceptance_upper"])
