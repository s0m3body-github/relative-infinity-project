import unittest
from math import cos, sin


class DistortedReturn(unittest.TestCase):
    def test_s_wave_finite_well_with_a_regular_origin(self):
        from quantum.electron_current.collision_light.response.distorted_return import (
            radial_wave as w,
        )

        # The logarithmic derivative at the edge fixes the unit-flux scattering phase.
        k, q, r = 1.25, 1.8, 1.2
        S = w.well_s_matrix(k, q, r)
        expected = (
            (q * cos(q * r) + 1j * k * sin(q * r))
            / (q * cos(q * r) - 1j * k * sin(q * r))
            * complex(cos(2 * k * r), -sin(2 * k * r))
        )
        self.assertAlmostEqual(abs(S - expected), 0.0)
        self.assertAlmostEqual(abs(w.well_s_matrix(k, k, r) - 1), 0.0)

    def test_ionization_spin_mixture_and_signed_asymmetry(self):
        from quantum.electron_current.collision_light.response.distorted_return import (
            spin,
        )

        self.assertEqual(spin.asymmetry(3, 1), 1 / 3)
        self.assertEqual(spin.asymmetry(0, 1), -1 / 3)
        self.assertEqual(spin.asymmetry(1, 0), 1)
        self.assertEqual(spin.asymmetry(2, 2), 0)

    def test_wave_normalization_and_boundary(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.distorted_return.measurements import (
            DATA,
        )

        check = readout.archive(DATA / "wave-validation.json")
        for grid in check["well"]:
            self.assertLess(grid["analytic_error"], 1e-11)
            self.assertLess(grid["boundary_vs_volume"], 1e-11)
            self.assertLess(grid["interior_error"], 1e-8)
            self.assertLess(grid["outgoing_log_derivative"], 1e-12)
        for key in ("free", "hermitian", "unphasing", "negative_eigenvalue"):
            self.assertLess(check["shell"][key], 1e-13)
        self.assertLess(check["shell"]["maximum_unitarity_error"], 1e-10)
        self.assertLess(check["shell"]["analytic_ground_field"], 1e-7)

    def test_same_phase_calibration_recovers_two_coherences(self):
        from copy import deepcopy
        from quantum.electron_current.collision_light.response.separated_pair import (
            phase,
        )
        from quantum.electron_current.collision_light.response.distorted_return import (
            measurements as m,
        )

        new, old = m.phase(), phase.report()
        self.assertTrue(m.same_phase_protocol(old, new))
        changed = deepcopy(new)
        changed["external_training"][0]["observed"] += 1e-5
        self.assertFalse(m.same_phase_protocol(old, changed))
        paired = dict(
            (p["setting"], (p, q))
            for p, q in zip(
                old["comparison"]["points"], new["comparison"]["points"], strict=True
            )
        )
        for setting in ("100 deg, R", "120 deg, R"):
            p, q = paired[setting]
            self.assertGreater(abs(p["signed_hajduch_bars"]), 1)
            self.assertLess(abs(q["signed_hajduch_bars"]), 1)
            self.assertLess(abs(q["signed_standard_bars"]), 1)
        self.assertEqual(
            (new["metrics"]["within_one"], new["metrics"]["within_two"]), (14, 21)
        )
        self.assertEqual(
            (
                new["standard"]["metrics"]["within_one"],
                new["standard"]["metrics"]["within_two"],
            ),
            (17, 21),
        )

    def test_published_partial_waves_leave_backward_count_short(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.distorted_return.measurements import (
            DATA,
        )
        from quantum.electron_current.collision_light.response.angular_exchange.primary import (
            points,
        )

        observed = next(r for r in points("summed") if r.angle == 100)
        floor = observed.observed - observed.two_sd
        self.assertLessEqual(floor, observed.reference)
        bounds = readout.archive(DATA / "bounds.json")
        self.assertLess(bounds["independent_spins"]["backward"]["range"][1], floor)
        self.assertEqual(
            bounds["independent_spins"]["phase"]["all_reference_outer_picks"][
                "outer_cells"
            ],
            0,
        )
        self.assertGreater(
            bounds["independent_spins"]["phase"]["two_populations_outer_picks"][
                "outer_cells"
            ],
            0,
        )
        for d in readout.archive(DATA / "matrix-diagnostic.json").values():
            both = [
                r
                for r in d["trials"]
                if (r["first_J"], r["last_J"], len(r["orbitals"])) == (0, 4, 3)
            ]
            self.assertEqual({r["published_channels"] for r in both}, {"70", "80"})
            for r in both:
                b = r["angles"]["100"]
                self.assertLess(b["rounding"]["sum"][1], floor)
                self.assertLess(b["rounding"]["split"][1], 1.54)
                self.assertLess(b["rounding"]["sum"][0], b["values"]["sum"])

    def test_ionization_detector_and_both_measurement_columns(self):
        from math import fsum
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.distorted_return import (
            measurements as m,
            spin,
        )

        obs = list(m.ion_rows())
        self.assertEqual([r["energy_eV"] for r in obs], [57, 77, 107, 147, 197])
        self.assertEqual(obs[0]["combined"], 0.236)
        self.assertEqual(obs[1]["combined_minus"], 0.023)
        self.assertEqual(obs[2]["rev_note"], "e")
        for n in (12, 34, 36):
            for r in obs:
                d = readout.archive(m.DATA / f"ion-{n}-{r['energy_eV']:g}.json")
                self.assertEqual(d["sectors"], 113)
                for law in d["laws"].values():
                    self.assertLess(law["flux_defect"], 2e-6)
                    s, t = map(fsum, zip(*law["by_state"].values(), strict=True))
                    self.assertAlmostEqual(
                        spin.asymmetry(s, t), law["finite"]["asymmetry"], places=12
                    )
                    self.assertEqual(law["finite"], law["angular_cuts"]["112"])
                    self.assertEqual(set(law["completed"]), {"144", "224"})
        p = m.ionization()
        self.assertEqual(p["metrics"]["within_two"], 5)
        self.assertEqual(p["standard"]["metrics"]["within_two"], 5)
        for q in p["comparison"]["points"]:
            self.assertLessEqual(abs(q["hajduch_combined_bars"]), 2)
            self.assertLessEqual(abs(q["standard_combined_bars"]), 2)

    def test_fit_enclosures_and_three_sample_beam_are_reproducible(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.distorted_return import (
            measurements as m,
            spin,
        )

        checks = readout.archive(m.DATA / "accuracy.json")
        for row in m.ion_rows():
            e = row["energy_eV"]
            fit = checks["calibration"][str(float(e))]
            centre = readout.archive(m.DATA / f"ion-34-{e:g}.json")["laws"][
                "distorted"
            ]["finite"]
            s, t = fit["singlet_bohr2"], fit["triplet_bohr2"]
            self.assertLessEqual(s[0], centre["singlet"])
            self.assertLessEqual(centre["singlet"], s[1])
            self.assertLessEqual(t[0], centre["triplet"])
            self.assertLessEqual(centre["triplet"], t[1])
            self.assertEqual(
                fit["asymmetry"],
                [spin.asymmetry(s[0], t[1]), spin.asymmetry(s[1], t[0])],
            )
            self.assertLess(fit["asymmetry"][0], centre["asymmetry"])
            self.assertLess(centre["asymmetry"], fit["asymmetry"][1])
        beam = checks["beam"]
        self.assertEqual(beam["sampled_energies_eV"], [55.4, 57, 58.6])
        rows = [
            readout.archive(m.DATA / f"ion-34-{e:g}.json")["laws"]["distorted"][
                "finite"
            ]
            for e in beam["sampled_energies_eV"]
        ]
        self.assertEqual(beam["finite"], rows)
        yields = [
            sum(w * r[k] for w, r in zip([0.25, 0.5, 0.25], rows, strict=True))
            for k in ("singlet", "triplet")
        ]
        self.assertEqual(beam["example_asymmetry"], spin.asymmetry(*yields))
        extrema = [f(r["asymmetry"] for r in rows) for f in (min, max)]
        self.assertEqual(beam["arbitrary_positive_mixture"], extrema)
        self.assertLess(extrema[0], beam["example_asymmetry"])
        self.assertLess(beam["example_asymmetry"], extrema[1])
