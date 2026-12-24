"""Frozen new Brain experiments, compared with their original measurements and controls."""

import json
from pathlib import Path
import unittest

from gravity.orbits.lunar_echo import normal_points, records as lunar
from gravity.orbits.lunar_echo.rotation import records as rigid
from foundations.five_dimensional_model.clock_and_fall.ring import records as ring
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
    measurements,
)

DATA = json.loads(
    (
        Path(__file__).resolve().parents[1]
        / "repo/continuity/brain-parity-results.json"
    ).read_bytes()
)


class BrainTransfers(unittest.TestCase):
    def test_coupled_exit_keeps_the_100_degree_exclusion_and_an_adverse_20_degree_reading(
        self,
    ):
        summed = next(r for r in primary.points("summed") if r.angle == 100)
        t = next(
            r
            for r in primary.points("orbitals")
            if r.angle == 20 and r.label == "2s method 2"
        )
        ratio, width, ref = band_phase.ratio_rows()[100]
        reference = {
            "summed": (summed.observed, summed.two_sd, summed.reference),
            "s_over_p": (ratio, width, ref),
            "two_s_20": (t.observed, t.two_sd, t.reference),
        }
        for n in ("12", "34", "36"):
            target = DATA["hydrogen"][n]
            for bounds in target["independent_spin_100"].values():
                self.assertLess(bounds[1], summed.observed - summed.two_sd)
            self.assertEqual(target["reserved_50"]["finite"]["within"], 28)
            self.assertEqual(target["phase16"]["total"], 21)
            for x, row in zip(target["fletcher"], measurements.ion_rows(), strict=True):
                self.assertLessEqual(abs(x - row["rev"]), 2 * row["rev_error"])
            if n == "12":
                continue
            self.assertEqual(target["solver_choices"], 4096)
            self.assertEqual(set(target["printed_full_substitutions"]), {"70", "80"})
            for lo, hi in target["printed_full_substitutions"].values():
                self.assertLess(hi, summed.observed - summed.two_sd)
            for key, (obs, half, standard) in reference.items():
                direct = target["anchors"][key]
                self.assertEqual(
                    (direct["observed"], direct["printed_two_sd"], direct["standard"]),
                    (obs, half, standard),
                )
                self.assertLessEqual(abs(standard - obs), half)
                lo, hi = direct["mixed_range"]
                if key == "two_s_20" and n == "36":
                    self.assertGreaterEqual(lo, obs - half)
                    self.assertLessEqual(hi, obs + half)
                else:
                    self.assertLess(hi, obs - half)

    def test_lunar_material_on_the_exact_rigid_sample_with_a_common_detector(self):
        sample = [(p, r) for p, r in rigid.inputs() if p.utc >= "2021"]
        obs = [p for p, _ in sample]
        epochs = [obs[i] for i, *_ in normal_points.brackets(obs)]
        measured, old, historical, _ = rigid.errors(sample)
        rows = DATA["lunar"]["contrasts"]
        self.assertEqual(
            [(p.utc, normal_points.TARGETS[p.target]) for p in epochs],
            [(r[0], r[1]) for r in rows],
        )
        self.assertEqual((len(epochs), len({p.utc[:10] for p in epochs})), (358, 80))
        self.assertGreater(old.metrics["equal_night_rms_m"], 20)
        for row, y, d in zip(rows, measured, historical.predictions, strict=True):
            self.assertLess(abs(row[4] - (d - y.value)), 0.0001)
        for col in (2, 3, 4):
            self.assertLess(
                lunar.stats(epochs, [r[col] for r in rows])["equal_night_rms_m"],
                rigid.LIMIT,
            )
        change = lunar.stats(epochs, [r[2] - r[3] for r in rows])["equal_night_rms_m"]
        self.assertLess(change, 0.0007)

    def test_stanford_integrated_geometry_witnesses_on_nine_runs(self):
        rows = [r for r in ring.calibrated_settings() if r["channel"] != "beyond"]
        self.assertEqual((len(ring.phase.readings()), len(rows)), (9, 18))
        self.assertEqual(set(DATA["stanford"]), set(map(str, range(8))))
        pulls = []
        for witnesses in DATA["stanford"].values():
            witness = witnesses["all_18"]
            z = max(
                abs((p - r["observed"]) / r["se"])
                for p, r in zip(witness["all_phases_rad"], rows, strict=True)
            )
            self.assertAlmostEqual(z, witness["worst_statistical_pull"])
            pulls.append(z)
        self.assertGreater(min(pulls), 3.13)
        self.assertLess(min(pulls), 3.14)
