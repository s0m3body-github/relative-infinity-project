import unittest
from math import pi, sqrt


class SeparatedPair(unittest.TestCase):
    def test_isotropic_shell_and_exchange_have_the_coincident_limit(self):
        from quantum.electron_current.collision_light.response.separated_pair import (
            geometry,
        )

        self.assertAlmostEqual(geometry.direction_cosine(2, 2, 1), 0.875)
        self.assertAlmostEqual(geometry.direction_cosine(1, 2, 1), 1)
        self.assertAlmostEqual(geometry.direction_cosine(0.5, 0.5, 1), -1)
        # One s-s wave. The rotational integral is 1/(4 pi).
        mean = geometry.exchange_average(2.0, 2.0, 2.0)
        self.assertEqual(mean, (4.0, 0.0))
        self.assertEqual(geometry.exchange_average(1.0, 4.0, 2.0), (4.5, 0.5))
        self.assertAlmostEqual(
            geometry.body_coefficient(0, 0, 0, 0, False), 1 / sqrt(4 * pi)
        )
        self.assertAlmostEqual(
            geometry.body_coefficient(0, 0, 0, 0, True), 1 / sqrt(4 * pi)
        )

    def test_per_encounter_and_transit_share_the_original_calibration(self):
        from quantum.electron_current.collision_light.response.separated_pair import (
            crossing,
        )

        for mode in ("per-encounter", "transit"):
            self.assertEqual(crossing.angle(mode, 0.008, 100), 0.008)
        self.assertEqual(crossing.angle("per-encounter", 0.008, 50), 0.008)
        self.assertAlmostEqual(crossing.angle("transit", 0.008, 50), sqrt(2) * 0.008)

    def test_reserved_counts_reproduce_the_historical_measurement_and_uncertainty(self):
        from copy import deepcopy
        from quantum.electron_current.collision_light.response.angular_exchange import (
            heldout,
        )
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
        )
        from simulator import parity

        original = heldout.report()
        updated = m.encounter()
        self.assertTrue(parity.same_measurement(original, updated))
        self.assertEqual(original["metrics"]["within"], 12)
        self.assertEqual(updated["metrics"]["within"], 28)
        self.assertEqual(updated["standard"]["metrics"]["within"], 28)
        self.assertEqual(len(updated["rotation_calibration"]["inversions"]), 25)
        altered = deepcopy(updated)
        altered["rotation_calibration"]["inversions"][2]["observed"] += 0.0001
        self.assertFalse(parity.same_measurement(original, altered))
        p = next(
            r
            for r in updated["comparison"]["points"]
            if r["setting"] == "50 eV, 107 deg"
        )
        self.assertAlmostEqual(p["hajduch"], 0.00472047812)
        self.assertAlmostEqual(p["signed_hajduch_bars"], 1.94655096)
        self.assertGreater(
            p["prediction_pixels"][1], 2 * p["observed_upper"] - p["observed"]
        )
        self.assertEqual(
            sum(
                r["hajduch_pass_for_all_pixel_picks"]
                for r in updated["comparison"]["points"]
            ),
            26,
        )
        q = m.archive(34, True)["models"]["per-encounter"]["50.0"]["panel"]
        self.assertEqual(
            [r["angle_deg"] for r in q if abs(r["signed_bars"]) > 2], [107]
        )

    def test_all_rotation_branches_and_energy_order(self):
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
            requirements as req,
        )
        from quantum.electron_current.collision_light import readout

        # A tangency can produce an isolated point and a disconnected allowed set.
        self.assertEqual(
            req.windows([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0, 0.0), [[0.0, 0.0]]
        )
        self.assertEqual(
            len(req.windows([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.25, 1.0)), 2
        )
        for tag in ("original", "seeded"):
            d = readout.archive(m.DATA / f"windows-34-{tag}.json")
            self.assertEqual(len(d["tables"]["sum100"]), 2)
            self.assertEqual(d["tables"]["ratio100"], [])
            self.assertLess(d["ratio_extrema"]["100"]["maximum"][0], 1.54)
            full = d["backward_ratio_full_turn"]
            self.assertLess(full["maximum"][0], 1.508)
            self.assertAlmostEqual(
                full["direct_maximum"], full["maximum"][0], places=11
            )
            interval = d["groups"]["forward_and_backward"][0]
            self.assertGreater(interval[0], d["groups"]["wide"][-1][-1])
            self.assertGreater(interval[0], d["calibration"]["upper"])
            self.assertFalse(
                any(d["monotone"]["wide/forward_and_backward/bars"].values())
            )

    def test_spatial_resolution_and_conserved_flux(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
        )

        check = readout.archive(m.DATA / "geometry-check.json")
        self.assertEqual(sorted(map(int, check["blocks"])), [0, 1, 3, 7, 17, 40])
        self.assertLess(
            max(v for row in check["blocks"].values() for v in row.values()), 1e-12
        )
        q = check["quadratures"]
        for k in ("forward", "total", "backward"):
            self.assertAlmostEqual(q["d1-r8-a6"][k], q["d1-r12-a10"][k], places=6)
        for e in (16.5, 19.6, 50, 54, 54.4, 55, 100, 200):
            law = m.result(34, 40, e)["laws"]["separated"]
            self.assertLess(law["flux_error"], 5e-11)
            self.assertLess(law["low_state_crosscheck"], 1e-10)

    def test_joint_optical_and_angular_exclusion_for_every_strength(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
        )

        for n, d, r, a in [
            (34, 1, 8, 6),
            (34, 1, 12, 10),
            (34, 0.5, 8, 6),
            (34, 2, 8, 6),
            (12, 1, 8, 6),
            (36, 1, 8, 6),
        ]:
            v = readout.archive(m.DATA / f"bounds-{n}-d{d:g}-r{r}-a{a}.json")
            self.assertGreater(v["cells"], 4000)
            self.assertLess(v["backward_sum"][1], 0.00542)
            self.assertLess(v["optical"]["angles"]["10"]["shape"][1], 2.79)
            self.assertGreater(v["optical"]["angles"]["10"]["required_lower"], 2.915)
            self.assertLess(
                v["optical"]["direct_crosscheck"], v["optical"]["remainder"]
            )
        f = readout.archive(m.DATA / "bounds-34-d1-r8-a6.json")
        self.assertEqual(f["regions"]["all50"]["inner"], [[-1, 1]])
        self.assertEqual(f["regions"]["sum100"]["outer"], [])
        self.assertLess(f["optical"]["total_enclosure"][1], 2.343)

    def test_independent_signed_phase_panel_and_incompatible_populations(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
            phase,
        )

        r = phase.report()
        self.assertEqual(r["metrics"]["within_one"], 14)
        self.assertEqual(r["standard"]["metrics"]["within_one"], 17)
        self.assertEqual(r["metrics"]["within_two"], 21)
        self.assertEqual(r["standard"]["metrics"]["within_two"], 21)
        pts = r["comparison"]["points"]
        self.assertEqual(len(pts), 21)
        self.assertTrue(all(p["scholz"] is not None for p in pts))
        self.assertLess(pts[2]["observed"], 0)
        self.assertGreater(pts[-1]["observed"], 0)
        v = readout.archive(m.DATA / "phase-bounds.json")
        self.assertEqual(v["reference_passing_one"], [])
        self.assertGreater(
            v["rows"]["20_lam"]["outer_picks"][0][0],
            v["rows"]["60_lam"]["outer_picks"][0][1],
        )
        self.assertTrue(v["rows"]["60_lam"]["reference_all_picks"])

    def test_same_calculation_reference_and_both_absolute_calibrations(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
        )

        d = readout.archive(m.DATA / "reference.json")["primary"]
        for row in d.values():
            self.assertLess(row["shape_range"][0], 2.915)
            self.assertGreater(row["shape_range"][1], 2.915)
            self.assertLess(row["integrated_interval"][1], 2.343)
        self.assertLess(d["70CC"]["sum100_range"][1], 0.00542)
        val = m.result(34, 40, 54.4)["laws"]["separated"]["totals"]["224"]["2p"]
        self.assertTrue(1.917 <= val <= 2.343)
        self.assertLess(val, 2.79 - 0.24)

    def test_independent_spin_relaxation_includes_the_shared_law(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.separated_pair import (
            measurements as m,
        )

        x = readout.archive(m.DATA / "spin-room.json")
        record = m.result(34, 40, 54.4)["laws"]["separated"]["low"]["100"]["excitation"]
        self.assertAlmostEqual(x["backward"]["diagonal_check"], record, places=11)
        self.assertLess(x["backward"]["range"][0], record)
        self.assertGreater(x["backward"]["range"][1], record)
        self.assertLess(x["backward"]["range"][1], 0.00542)
        self.assertEqual(x["phase"]["two_populations_outer_picks"]["outer_cells"], 0)
        self.assertGreater(x["phase"]["all_two"]["certified_cells"], 0)
