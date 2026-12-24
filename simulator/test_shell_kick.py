"""Pressure-driven clock, physical momentum cuts and independently calibrated radiation."""

import unittest
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

from cosmology.expansion_rate.acoustic.recombination.collision import directions
from gravity.compact_binary.strong_fall.moving_shell.kick import (
    optical,
    radiation,
    response,
    timing_archive,
)


class ShellKickTest(unittest.TestCase):
    def test_idle_guide_and_energy_transfer(self):
        x = response.load()
        self.assertTrue((x * (1 - x)).contains(2 * response.shell.TENSION))
        self.assertTrue((x / 2 - response.shell.TENSION - x * x / 2).contains(0))
        self.assertEqual(response.pulse(F(0)), 0)
        self.assertEqual(response.pulse(F(1, 32)), F(15, 8))
        self.assertEqual(response.pulse(F(1, 16)), 0)

    def test_return_and_momentum_are_resolved_by_the_same_kick(self):
        for later in (False, True):
            low, high = [response.solve(k, later) for k in (0, 1)]
            self.assertGreater(low["echo"].low, high["echo"].high)
            for record in (low, high):
                self.assertGreater(record["echo"].low, 0)
                self.assertGreater(record["body_momentum"].low, 0)
                self.assertGreater(record["cut_impulse"].low, 0)
                self.assertGreater(record["field_momentum_interval"].low, 0)
                self.assertTrue(
                    record["balanced_to_cut"].overlaps(
                        record["body_momentum"] + record["field_momentum_interval"]
                    )
                )
        self.assertGreater(response.solve(0, False)["echo"].low, 0)

    def test_no_signal_reaches_an_earlier_cut(self):
        self.assertEqual(response.solve(0, True, cut=F(5, 4))["cut_impulse"].high, 0)

    def test_wall_calibration_selects_the_sign_for_another_run(self):
        for storage, sign in ((0, 1), (1, -1)):
            early, late = [response.solve(storage, later) for later in (False, True)]
            self.assertGreater((sign * (late["echo"] - early["echo"])).low, 0)
            self.assertGreater((sign * (late["local_strain"] - F(1, 200))).low, 0)

    def test_additional_subdivision_and_an_internal_cut(self):
        for storage in (0, 1):
            fine = response.solve(storage, True)
            coarse = response.solve(storage, True, steps=32)
            self.assertTrue(fine["echo"].overlaps(coarse["echo"]))
            cut = response.solve(storage, True, cut=F(65, 64))
            self.assertGreater(cut["cut_impulse"].low, fine["cut_impulse"].high)
            shell = cut["body_momentum"] + cut["field_momentum_interval"]
            self.assertTrue(cut["balanced_to_cut"].overlaps(shell))

    def test_dated_optical_velocity_controls(self):
        fits = optical.reductions()
        self.assertEqual(len(fits["component_disagreements_over_2_kms"]), 3)
        fig = fits["selected"]["figure"]
        self.assertEqual(
            (fig["records"], fits["all_gemini"]["figure"]["records"]), (16, 18)
        )
        self.assertAlmostEqual(fig["amplitude_kms"], 171.42, places=2)
        self.assertLess(fig["q_if_already_corrected"], fig["q_if_unadjusted"])
        self.assertGreater(fits["selected"]["printed"]["reduced_chi_square"], 40)

    def test_timing_archive_retains_missing_durations_and_column_one_comments(self):
        with TemporaryDirectory() as work:
            directory = Path(work)
            (directory / "J1738+0333.par").write_text(
                "NTOA 2\nPBDOT -3.8e-14 1 8e-15\nPB .35\nTASC 52500\n"
            )
            (directory / "J1738+0333_all.tim").write_text(
                "INCLUDE data.tim\nC INCLUDE unused.tim\n"
            )
            (directory / "data.tim").write_text(
                "FORMAT 1 -sys extra\nCJ1 1400 55001 4 jb -sys J\n"
                "J2 1400 55002 4 jb -sys J\n N3 1400 55003 3 ncy -tobs 4500 -sys N\n"
            )
            groups, info = timing_archive.audit(directory)
        self.assertEqual((info["arrivals"], info["without_duration"]), (2, 1))
        self.assertIsNone(groups[0]["maximum_s"])
        self.assertTrue(
            0
            < F(info["isolated_secular_harmonic_relative_to_envelope_upper"])
            < F(1, 25)
        )

    def test_scalar_luminosity_is_calibrated_by_static_work(self):
        for moment in (
            ((0, 1, 0), (1, 0, 0), (0, 0, 0)),
            ((3, -4, 7), (-4, 2, 1), (7, 1, -1)),
        ):
            trace = sum(moment[i][i] for i in range(3))
            norm = sum(v * v for row in moment for v in row)
            fourteen = sum(
                weight
                * (
                    trace
                    - sum(
                        projector[i][j] * moment[i][j]
                        for i in range(3)
                        for j in range(3)
                    )
                )
                ** 2
                for weight, projector in directions()
            )
            six = radiation.six_axis_mean_square(moment)
            self.assertEqual(six, fourteen)
            self.assertEqual(six, F(trace**2 + 2 * norm, 15))
        self.assertEqual(
            radiation.six_axis_mean_square(((0, 1, 0), (1, 0, 0), (0, 0, 0))), F(4, 15)
        )
        self.assertEqual(radiation.circular_fraction(), F(1, 6))
        self.assertLess(radiation.scalar_decay("0.35479074", "0.181", "8.1").high, 0)

    def test_orbital_scoring_keeps_both_timing_campaigns_and_clock_controls(self):
        psr = radiation.pulsar_report()
        self.assertEqual((psr["status"], psr["standard"]["status"]), ("GAP", "PASS"))
        self.assertGreaterEqual(len(psr["comparison"]["points"]), 2)
        self.assertGreater(psr["metrics"]["minimum_gap_fs_s"], 13)
        data = radiation.eclipse_report()
        self.assertEqual((data["status"], data["standard"]["status"]), ("GAP", "PASS"))
        self.assertEqual(len(data["comparison"]["points"]), 8)
        self.assertEqual(data["journal_control"]["records"], 11)
        self.assertGreater(
            data["best_scalar_in_box_joint_square"], data["metrics"]["threshold"]
        )
        self.assertGreater(data["journal_control"]["tensor"]["joint_square"], 19.68)
