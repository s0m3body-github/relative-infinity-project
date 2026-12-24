"""Physical invariants and independent reference calculations for bound hydrogen."""

from fractions import Fraction as F
from unittest import TestCase

from gravity.quantum_exchange.hydrogen_source import atom
from simulator.evidence import evaluate


class AtomicSourceTests(TestCase):
    def test_a_closed_charge_field_exchange_fixes_the_relative_source_weight(self):
        for x, y in [(0, 1), (2, -3), (F(3, 5), F(4, 5))]:
            for u in [F(0), F(1, 2), F(-1, 3)]:
                with self.subTest(x=x, y=y, u=u):
                    after_x, after_y = atom.plasma_midpoint(x, y, u)
                    self.assertEqual(after_x - x, u * (after_y + y))
                    self.assertEqual(after_y - y, -u * (after_x + x))
                    work = u * (x + after_x) * (y + after_y) / 2
                    self.assertEqual((after_x**2 - x**2) / 2, work)
                    self.assertEqual((after_y**2 - y**2) / 2, -work)
        x, y = atom.plasma_midpoint(0, 1, F(1, 2))
        for a, b in [(1, 1), (1, 0), (0, 1), (2, -1)]:
            source_change = (a * x * x + b * (y * y - 1)) / 2
            self.assertEqual(source_change, (a - b) * F(8, 25))

    def test_normalization_orthogonality_and_stationary_stress(self):
        for n in range(1, 7):
            for l in range(n):
                level = (n, l)
                self.assertEqual(atom.radial_square(level, level, 0), 1)
                self.assertEqual(atom.radial_square((n + 1, l), level, 0), 0)
                kinetic, coulomb = atom.virial_energies(level)
                self.assertEqual(2 * kinetic + coulomb, 0)
                self.assertEqual(kinetic + coulomb, -F(1, 2 * n**2))

    def test_transition_current_and_independent_electric_dipole(self):
        self.assertEqual(atom.decay_coefficient((2, 1), "current"), F(256, 6561))
        for n in range(2, 7):
            for l in range(n):
                for m in range(1, n):
                    for j in range(m):
                        args = ((n, l), (m, j))
                        current = atom.dipole_coefficient(*args, "current")
                        self.assertEqual(
                            current, atom.dipole_coefficient(*args, "length")
                        )
                        if abs(l - j) != 1:
                            self.assertEqual(current, 0)
        self.assertEqual(atom.decay_coefficient((2, 0), "current"), 0)
        with self.assertRaises(ValueError):
            atom.decay_coefficient((2, 1), "unrecognized")

    def test_sourced_transition_in_two_coordinate_descriptions(self):
        for n in range(3, 9):
            for m in range(1, n):
                with self.subTest(d=n, s=m):
                    t = atom.transition_stress(n, m)
                    self.assertEqual(t.kinetic + t.binding, t.quadrupole)
        line = atom.transition_stress(3, 1)
        self.assertEqual(line.kinetic / line.quadrupole, F(4, 5))
        self.assertEqual(line.binding / line.quadrupole, F(1, 5))
        self.assertEqual((line.kinetic / line.quadrupole) ** 2, F(16, 25))
        # A sign flip can fake the intensity of this single line.
        self.assertEqual((line.kinetic - 9 * line.binding) ** 2, line.quadrupole**2)
        other = atom.transition_stress(3, 2)
        self.assertEqual(other.binding / other.quadrupole, F(7, 8))
        self.assertEqual(
            ((other.kinetic - 9 * other.binding) / other.quadrupole) ** 2, F(961, 16)
        )

    def test_a_conserved_curvature_term_can_survive_the_radiation_tests(self):
        for q in [(0, 2, 0, 0), (5, 3, 0, 4), (2, 1, -3, 4)]:
            with self.subTest(q=q):
                tensor = atom.scalar_improvement(q)
                covariant_q = (-q[0], *q[1:])
                for nu in range(4):
                    self.assertEqual(
                        sum(covariant_q[i] * tensor[i][nu] for i in range(4)), 0
                    )
                    self.assertEqual(tensor[nu], tuple(col[nu] for col in tensor))
        static = atom.scalar_improvement((0, 2, 0, 0))
        self.assertEqual(abs(static[0][0]), 4)
        self.assertEqual(atom.scalar_improvement((0, 0, 0, 0))[0][0], 0)
        wave = atom.scalar_improvement((5, 0, 0, 5))
        self.assertEqual(wave[1][1] - wave[2][2], 0)
        self.assertEqual(wave[1][2], 0)

    def test_radiation_scale_recoil_and_neutral_equal_mass_control(self):
        self.assertEqual(atom.gravity_coefficient(3, 1), F(1, 360))
        gravity, electric = atom.quadrupole_rates(3, 1)
        self.assertTrue(F("5.6e-40") < gravity < F("5.8e-40"))
        self.assertTrue(590 < electric < 596)
        equal_gravity, equal_electric = atom.quadrupole_rates(3, 1, mass_ratio=1)
        self.assertEqual(equal_electric, 0)
        self.assertGreater(equal_gravity, 0)
        self.assertTrue(F("1.81e-35") < atom.mass_gap(2, 1) < F("1.83e-35"))
        self.assertEqual(atom.mass_gap(3, 1), atom.mass_gap(3, 2) + atom.mass_gap(2, 1))

    def test_measured_record_is_paired_and_keeps_each_campaign(self):
        (report,) = evaluate(case="hydrogen-radiative-lifetimes")
        points = report["comparison"]["points"]
        self.assertEqual(len(points), 12)
        distinct = {p["setting"] for p in points}
        self.assertEqual(len(distinct), len(points))
        self.assertTrue(
            {1.600, 5.58, 5.50, 11.25, 21.9} <= {p["observed"] for p in points}
        )
        for p in points:
            self.assertTrue(p["source"].startswith("https://doi.org/"))
            self.assertEqual(p["hajduch_minus_observed"], p["hajduch"] - p["observed"])
            self.assertEqual(
                p["standard_minus_observed"], p["standard"] - p["observed"]
            )
            self.assertEqual(p["hajduch_minus_standard"], p["hajduch"] - p["standard"])
            self.assertGreater(p["observed_se"], 0)
        for key, result in [("hajduch", report), ("standard", report["standard"])]:
            within = sum(
                abs(p[key] - p["observed"]) <= 2 * p["observed_se"] for p in points
            )
            self.assertEqual(result["metrics"]["within_two_quoted_errors"], within)
            self.assertEqual(
                result["status"], "PASS" if within == len(points) else "GAP"
            )

    def test_a_common_radiative_scale_against_each_measured_pair(self):
        from gravity.quantum_exchange.hydrogen_source import records

        data = records.read_lifetimes()
        ratio = atom.decay_coefficient((2, 1), "current") / atom.decay_coefficient(
            (3, 1), "current"
        )
        self.assertEqual(ratio, F(16000000000, 4844793303))
        early = [r for r in data if r.campaign == "Bickel–Goodman 1966"]
        late = [r for r in data if r.campaign == "Chupp et al. 1968"]
        fit = records.common_scale(early)
        self.assertGreater(fit.lower, fit.upper)
        self.assertEqual(
            fit.min_errors,
            (F("5.58") - ratio * F("1.600")) / (F("0.13") + ratio * F("0.004")),
        )
        self.assertEqual(records.common_scale(data), fit)
        touching = records.common_scale(early, fit.min_errors)
        self.assertEqual(touching.lower, touching.upper)
        compatible = records.common_scale(late)
        self.assertLess(compatible.lower, 1)
        self.assertGreater(compatible.upper, 1)
