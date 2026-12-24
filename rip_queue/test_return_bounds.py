import json
from pathlib import Path
import unittest

import numpy as np
from quantum.electron_current.collision_light import readout, records

from . import return_bounds as bounds
from .interior_detector import observables


class ReturnBounds(unittest.TestCase):
    def test_integer_exclusion_on_all_six_targets_and_independent_J3_checks(self):
        data = json.loads(
            Path("repo/continuity/hydrogen-angular-reach.json").read_bytes()
        )
        certificate = data["certificate"]
        common = bounds.common_bound()
        self.assertEqual(certificate["bound"], common)
        self.assertEqual(
            set(certificate["targets"]), {"12", "34", "36", "g2", "angular", "radial"}
        )
        self.assertEqual((common["limit"], common["amplitude_error"]), (7.30, 1e-5))
        self.assertEqual(
            (common["first"], common["last"], common["last_j"]), (20, 120, 2)
        )
        for name, target in certificate["targets"].items():
            record = dict(target, rows=data["rows"], sectors=[])
            allowance = bounds.verify_bound(record, common)
            self.assertAlmostEqual(allowance, target["error_allowance"])
            higher = certificate["through_three"][name]
            if name in ("34", "radial", "angular", "g2"):
                self.assertEqual(higher["last_j"], 3)
                self.assertAlmostEqual(
                    bounds.verify_bound(record, higher), higher["error_allowance"]
                )
        self.assertEqual(data["withheld"]["hold-forward"]["misses"]["10 summed"], 450)
        self.assertEqual(data["withheld"]["hold-backward"]["passes"], 155)
        self.assertEqual(data["free"]["0,1,2"]["34"], 0)
        self.assertGreater(min(data["free"]["0,1,2,3,4"].values()), 0)

    def test_free_angular_columns_match_direct_partial_waves_in_both_spins(self):
        run = readout.archive(records.NOMINAL)
        energy, angles = 54.4, [10, 40, 100, 140]
        speeds = np.array(
            [[x[0] for x in readout.amplitudes(run, energy, a)] for a in angles]
        )
        cols, names = bounds.angular_columns(energy, angles, speeds, range(6))
        rng = np.random.default_rng(413)
        change = rng.normal(size=len(names)) + 1j * rng.normal(size=len(names))
        blocks = {str(j): {"columns": []} for j in range(6)}
        for z, (j, label, ell, spin) in zip(change, names, strict=True):
            column = [label, ell, [0.0, 0.0], [0.0, 0.0], 0.0]
            column[2 + spin] = [z.real, z.imag]
            blocks[str(j)]["columns"].append(column)
        altered = dict(
            settings={"lmax": 5}, target=run["target"], partials={"54.4": blocks}
        )
        direct = [
            [v for _, v in readout.amplitudes(altered, energy, a, topup=False)]
            for a in angles
        ]
        np.testing.assert_allclose(cols @ change, direct, atol=1e-13)
        self.assertEqual(len(names), 4 + 5 * 6)

    def test_quadratics_include_signed_coherence_and_spin_speeds(self):
        rng = np.random.default_rng(12612)
        design = rng.normal(size=(4, 2, 5)) + 1j * rng.normal(size=(4, 2, 5))
        speeds = np.array([1.0, 0.42, 0.42, 0.42])
        v = np.r_[1, rng.normal(size=4) + 1j * rng.normal(size=4)]
        direct = observables((design @ v)[None], speeds)
        for channel, (n, d) in bounds.forms(speeds, design).items():
            y = np.vdot(v, n @ v) / np.vdot(v, d @ v)
            np.testing.assert_allclose(y, direct[channel][0], atol=1e-14)

    def test_negative_combination_excludes_every_complex_source(self):
        # |z|² >= 4 and |z+i|² <= 1/4 are incompatible.
        cuts = np.array([[[-4, 0], [0, 1]], [[-0.75, 1j], [-1j, -1]]])
        result = bounds.separate(cuts)
        self.assertIsNotNone(result)
        self.assertGreater(result["margin"], 0)
        self.assertTrue(all(w >= 0 for w in result["weights"]))
        self.assertIsNone(bounds.separate(cuts[:1]))

    def test_exact_check_rejects_an_indefinite_or_zero_combination(self):
        q = np.array([[-2.0, 1j], [-1j, -1.0]])
        self.assertTrue(bounds.negative(q, 0.1))
        self.assertFalse(bounds.negative(q, 0.5))
        self.assertFalse(bounds.negative(q * 0, 0))
        self.assertFalse(bounds.negative(-q, 0))

    def test_disk_includes_zero_interior_extremum_and_boundary(self):
        # 3 + 2 Re z - 2 Im z - 2|z|² peaks at (1-i)/2.
        q = np.array([[3, 1 + 1j], [1 - 1j, -2]])
        self.assertAlmostEqual(bounds.maximum(q, 1.5), 4.0)
        self.assertAlmostEqual(bounds.maximum(q, 0.0), 3.0)
        self.assertAlmostEqual(bounds.maximum(-q, 1.0), -1 + 2 * np.sqrt(2))
