import unittest
from math import cos, pi, sqrt
from quantum.electron_current.collision_light.angular import cg, harmonic
from .hex_incident import bray_t, parameters, read_tmat


class IndependentAmplitudes(unittest.TestCase):
    def test_hex_and_project_partial_amplitudes_match_for_all_angular_ranks(self):
        for j in range(33):
            for l, ell in [(0, j), (1, j + 1)] + ([(1, j - 1)] if j else []):
                x = complex(0.7, -0.22)
                t = bray_t(x, j, l, ell)
                y = harmonic(ell, 0, cos(1.2))
                f = (
                    -2
                    * pi
                    * sqrt(pi * (2 * j + 1))
                    * 1j ** (j - ell)
                    * cg(l, 0, ell, 0, j)
                    * y
                    * t
                )
                self.assertAlmostEqual(abs(f + x * y / (2 * pi)), 0)

    def test_deck_uses_total_energy_and_sql_checks_incident_energy(self):
        deck = parameters(5, "base")
        self.assertIn("5 * 0 2 -1 1\n1 -1\nE ", deck)
        self.assertIn("1 2 -1\n* *\n-1", deck)
        self.assertIn("E 2.998", deck)
        with self.assertRaises(ValueError):
            read_tmat(
                'INSERT OR REPLACE INTO "tmat" VALUES (1,0,0,2,0,0,5,0,3.0,5,1.0,0.0);',
                5,
            )

    def test_aborted_attempt_before_the_completed_checkpoint_is_auditable(self):
        from .parallel_reductions import verified_steps

        run = {"step": 2, "total": 2}
        receipts = [
            {"step": 0, "ok": False},
            {"step": 0, "ok": True},
            {"step": 1, "ok": True},
        ]
        self.assertTrue(verified_steps(run, receipts))
        self.assertFalse(verified_steps(run, receipts[1:2]))
        self.assertFalse(verified_steps(run, receipts + [{"step": 1, "ok": False}]))
