"""Physical rotation upstream of a fixed receiver and its identifiability limits."""

import unittest
from fractions import Fraction as F

from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan import receiver
from foundations.local_dynamics.motion_phase.molecular_qutrit.receiver_cycle import (
    calibration as cal,
)


def signals(u, v, x, y, offset=(7, -4)):
    points = {}
    for angle, (a, b) in zip((0, 90, 180, 270), ((x, y), (-y, x), (-x, -y), (y, -x))):
        points[angle] = tuple(F(o + a * i + b * j) for o, i, j in zip(offset, u, v))
    return points


class ReceiverTests(unittest.TestCase):
    def test_shear_reflection_offset_and_original(self):
        for v in [(2, 1), (2, -1)]:
            t = signals((3, 0), v, 1, 0)
            s = signals((3, 0), v, -2, 3)
            self.assertEqual(receiver.relative(s[0], t[0], (7, -4))[0], 0)
            self.assertEqual(cal.reference(t, s[0])[0], -2)
            shifted = signals((3, 0), v, -2, 3, (31, 44))
            self.assertEqual(cal.both(t, shifted)[:3], (-2, 3, 0))
            self.assertEqual(cal.opposite(shifted), (0, 0))

    def test_one_output_and_ambiguous_half_turn(self):
        t = signals((2, 0), (2, 0), 1, 0)
        s = signals((2, 0), (2, 0), 0, 1)
        self.assertEqual(t[0], s[0])
        self.assertEqual(t[180], s[180])
        opposite_sign = signals((2, 0), (2, 0), -1, 2)
        self.assertEqual(opposite_sign[0], t[0])
        self.assertEqual(cal.both(t, opposite_sign)[:2], (-1, 2))
        with self.assertRaises(ValueError):
            cal.reference(t, s[0])
        self.assertEqual(cal.both(t, s)[:3], (0, 1, 0))
        with self.assertRaises(ValueError):
            cal.both(signals((0, 0), (0, 0), 1, 0), s)

    def test_resolved_signal_in_arbitrarily_small_exact_units(self):
        tiny = F(1, 10**30)
        t = signals((tiny, 0), (0, 0), 1, 0)
        s = signals((tiny, 0), (0, 0), -2, 1)
        self.assertEqual(cal.both(t, s), (-2, 1, 0, 0))

    def test_outward_reading_bounds_and_unresolved_denominators(self):
        t = signals((3, 1), (-1, 2), 1, 0)
        s = signals((3, 1), (-1, 2), F(-1, 3), F(4, 5))
        t[90] = (t[90][0] + F(1, 20), t[90][1])
        s[0] = (s[0][0], s[0][1] - F(1, 20))
        radii = dict.fromkeys(t, F(1, 20))
        x, e = cal.reference(t, s[0], radii, radii[0])
        self.assertLessEqual(abs(x + F(1, 3)), e)
        x, y, residual, e = cal.both(t, s, radii, radii)
        self.assertLessEqual(abs(x + F(1, 3)), e)
        self.assertGreater(residual, 0)
        for estimator in [
            lambda: cal.reference(t, s[0], dict.fromkeys(t, 10)),
            lambda: cal.both(t, s, dict.fromkeys(t, 10)),
        ]:
            with self.assertRaises(ValueError):
                estimator()

    def test_entirely_reserved_fourth_and_third_harmonic_alias(self):
        t = signals((2, 1), (1, 3), 1, 0)
        s = signals((2, 1), (1, 3), 1, -2)
        original = cal.both(t, s)
        s[270] = (s[270][0] + 1, s[270][1])
        self.assertEqual(cal.both(t, s), original)
        self.assertEqual(cal.opposite(s), (1, 0))
        # cos(3ψ) takes exactly the same four cardinal values as cos(ψ).
        cos = [1, 0, -1, 0]
        self.assertEqual([cos[(3 * j) % 4] for j in range(4)], cos)

    def test_collinearity_radius(self):
        self.assertEqual(cal.line_radius_sq((0, 0), (3, 0), (0, 4)), F(36, 25))
        self.assertEqual(cal.line_radius_sq((2, -1), (2, -1), (2, -1)), 0)

    def test_collinear_science_already_has_an_exact_simple_readout(self):
        for v in [(2, 1), (2, 0)]:
            t = signals((3, 0), v, 1, 0)
            s = signals((3, 0), v, -2, 0)
            self.assertEqual(receiver.relative(s[0], t[0], (7, -4))[0], -2)
            self.assertEqual(cal.both(t, s)[:3], (-2, 0, 0))

    def test_master_sheet_export_and_one_live_channel(self):
        import csv
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from foundations.local_dynamics.motion_phase.molecular_qutrit.receiver_cycle import (
            sheet,
        )
        from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan import (
            assay,
        )

        with TemporaryDirectory() as work:
            folder = Path(work)
            path = folder / "test.csv"
            sheet.template(path, 2)
            with path.open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 360)
            for i, row in enumerate(rows):
                if i < 180:
                    reflected = rows[179 - i]
                    for key in ("route", "phase_deg", "kind", "hahn_deg"):
                        self.assertEqual(row[key], reflected[key])
                x = 2 if row["route"] == "A" else -1
                pars = {"thermal": (1, 0), "science": (x, 1), "blank": (0, 0)}
                sig = signals((3, 0), (2, 1), *pars[row["kind"]])
                row["i"], row["q"] = sig[int(row["hahn_deg"])]
                row["radius"] = 0

            def save():
                with path.open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=sheet.FIELDS)
                    writer.writeheader()
                    writer.writerows(rows)

            save()
            summary = sheet.convert(path, folder / "iq")
            self.assertEqual(
                [(r["resolved"], r["exceeded"]) for r in summary], [(40, 0)] * 3
            )
            for m in sheet.METHODS:
                with (folder / "iq" / m / "signed_echoes.csv").open() as stream:
                    result = assay.block(
                        list(csv.DictReader(stream))[:20], assay.scale()
                    )
                self.assertGreater(result["primary_gap"], 0)
            summary = sheet.convert(path, folder / "single", "i")
            self.assertEqual([r["resolved"] for r in summary], [40, 0, 40])
            self.assertFalse((folder / "single" / "reference_only").exists())
            rows[7]["i"] = 555
            save()
            summary = sheet.convert(path, folder / "corrupt")
            self.assertGreater(summary[2]["exceeded"], 0)
            rows.pop()
            save()
            with self.assertRaises(ValueError):
                sheet.convert(path, folder / "missing")
