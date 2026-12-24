import unittest
from datetime import datetime


class TwoStations(unittest.TestCase):
    def test_sessions_longer_than_twelve_hours_and_midnight_rollover(self):
        from gravity.orbits.lunar_echo.attitude.archive import utc_at

        start = datetime(2026, 4, 28, 0, 12, 31)
        end = datetime(2026, 4, 28, 23, 48, 7)
        self.assertEqual(
            utc_at(start, end, "82896.2"), "2026-04-28T23:01:36.200000000000"
        )
        start = datetime(2026, 4, 28, 23, 57, 10)
        end = datetime(2026, 4, 29, 0, 2, 20)
        self.assertTrue(utc_at(start, end, "136.2").startswith("2026-04-29T00:02:16."))

    def test_station_covariance_and_frozen_outcomes(self):
        from gravity.orbits.lunar_echo.attitude.records import apache, grasse

        for r, n, dates, brackets, nights, formal in [
            (apache(), 112, 19, 33, 9, 33),
            (grasse(), 269, 21, 128, 14, 0),
        ]:
            self.assertEqual(
                (r["returns"], r["observing_dates"], r["formal_brackets"]),
                (n, dates, formal),
            )
            m = r["contrast"]
            self.assertEqual(
                (m["combined"]["n"], m["combined"]["nights"]), (brackets, nights)
            )
            self.assertLess(m["combined"]["equal_night_rms_m"], 0.10)
            self.assertGreater(m["precession"]["equal_night_rms_m"], 0.2)
            self.assertLess(r["fine_step_rms_change_m"], 0.002)
            self.assertLess(
                m["de421"]["equal_night_rms_m"], m["combined"]["equal_night_rms_m"]
            )
            self.assertEqual(r["comparison"]["max_abs_model_difference"], 0.0)
            for bracket in r["bracket_design"]:
                self.assertAlmostEqual(sum(bracket["weights"]), 0.0)


class SpinContrasts(unittest.TestCase):
    def test_all_shot_counts_and_control_only_drift(self):
        from quantum.energy_exchange.simultaneous_drives.exposure.drift.records import (
            report,
        )

        r = report()
        self.assertEqual(
            (
                r["audited_repetitions"],
                r["audited_selection_bins"],
                r["audited_readouts"],
            ),
            (27600000, 13800, 13799),
        )
        self.assertEqual((r["selected_mismatches"], r["readout_mismatches"]), (0, 0))
        self.assertEqual(len(r["comparison"]["points"]), 5)
        for line in r["sensitivity"].values():
            self.assertGreater(line["block_jackknife_chi2"], 11.07)
            self.assertLess(line["after_linear_drift_chi2"], 11.07)
            self.assertLess(line["by_spin"]["Q3"]["value_kHz"], -200)
            self.assertGreater(line["by_spin"]["Q5"]["value_kHz"], 85)
            for record in line["by_spin"].values():
                control = record["fitted_drift"]
                self.assertFalse(
                    {10, 20}.intersection(control["control_amplitude_indices"])
                )
                self.assertFalse(
                    {6, 24}.intersection(control["control_duration_indices"])
                )
        self.assertGreater(r["sensitivity"]["rabi"]["by_spin"]["Q6"]["value_kHz"], 1000)
        self.assertLess(r["sensitivity"]["gaussian"]["by_spin"]["Q6"]["value_kHz"], 0)
