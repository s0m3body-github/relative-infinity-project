import cmath
import math
import unittest


class FrozenCollisionPhase(unittest.TestCase):
    def test_one_fixed_length_recovers_the_calibration_and_rotates_both_returns(self):
        from rip_queue.spin_energy import transported

        mean = complex(0.3, -0.5)
        for energy in (16.5, 50.0, 54.4, 100.0):
            self.assertEqual(transported(mean, energy, "constant"), mean)
            time = math.sqrt(54.4 / energy)
            angle, spread = cmath.phase(mean), math.acos(abs(mean))
            expected = (
                sum(cmath.exp(1j * time * (angle + s * spread)) for s in (-1, 1)) / 2
            )
            self.assertAlmostEqual(transported(mean, energy, "fixed-length"), expected)
            self.assertLessEqual(abs(expected), 1.0)
        self.assertAlmostEqual(transported(mean, 54.4, "fixed-length"), mean)
        with self.assertRaises(ValueError):
            transported(1.1, 50.0, "fixed-length")
        with self.assertRaises(ValueError):
            transported(mean, 0.0, "fixed-length")

    def test_the_same_p_phase_acts_on_both_magnetic_substates(self):
        from rip_queue.spin_transfer import detector, mean_product
        from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS

        waves = [
            [
                (
                    1.0,
                    [complex(i + s * 0.4 + off, i * 0.3 - off * 0.2) for s in range(2)],
                )
                for i in range(4)
            ]
            for off in (0.0, 0.4, 1.0)
        ]
        s_means = (0.35 + 0.3j, 0.29 - 0.2j)
        p_means = (-0.2 + 0.1j, -0.4 + 0.3j)
        values = detector(waves, s_means, True, p_phases=p_means)

        def term(i, j, phases):
            return sum(
                w
                * mean_product(
                    waves[2][i][1][s] - (waves[1][i][1][s] - waves[0][i][1][s]),
                    waves[1][i][1][s] - waves[0][i][1][s],
                    waves[2][j][1][s] - (waves[1][j][1][s] - waves[0][j][1][s]),
                    waves[1][j][1][s] - waves[0][j][1][s],
                    phases[s],
                )
                for s, w in enumerate(SPIN_WEIGHTS)
            )

        p = (term(2, 2, p_means) + 2 * term(3, 3, p_means)).real
        self.assertAlmostEqual(values["two_s"], term(1, 1, s_means).real)
        self.assertAlmostEqual(values["two_p"], p)
        self.assertAlmostEqual(values["imag"], term(3, 2, p_means).imag / p)
