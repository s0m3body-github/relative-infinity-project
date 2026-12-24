from fractions import Fraction as F
import unittest


class PhaseDistribution(unittest.TestCase):
    def test_whole_angular_panel_distinguishes_shared_and_independent_orbital_phases(
        self,
    ):
        from .orbital_phases import certificate, share_orbitals

        # s singlet needs Re(z) >= .7 while p singlet needs Re(z) <= -.7.
        cuts = [
            (-F(7, 10), 1, 0, 0, 0, 0, 0, 0, 0),
            (-F(7, 10), 0, 0, 0, 0, -1, 0, 0, 0),
        ]
        self.assertEqual(certificate(cuts)["decision"], "witness")
        self.assertEqual(
            certificate([share_orbitals(c) for c in cuts])["decision"], "excluded"
        )

    def test_signed_photon_product_averages_before_the_detector_ratio(self):
        from .spin_transfer import mean_product

        a, b = 1 + 2j, 2 - 1j
        c, d = -2j, 1 + 3j
        for z, probability in ((1j, 1), (-1j, 0), (0.4j, 0.7)):
            expected = (
                probability * (a + 1j * b) * (c + 1j * d).conjugate()
                + (1 - probability) * (a - 1j * b) * (c - 1j * d).conjugate()
            )
            self.assertAlmostEqual(mean_product(a, b, c, d, z), expected)

    def test_spin_solver_certifies_impossible_controls_and_a_possible_alternative(self):
        from .spin_phase import certify

        obj = (0, 1, 0, 1, 0)
        impossible = certify(obj, [(-3, 1, 0, 1, 0)], 0, 1)
        self.assertTrue(impossible["controls_excluded"])
        ordinary = certify(obj, [(1, -1, 0, -1, 0)], F(1, 4), F(3, 4))
        self.assertFalse(ordinary["excluded"])
        self.assertIsNotNone(ordinary["two_s_witness"])

    def test_independent_spin_disks_and_a_signed_count_bound(self):
        from .spin_phase import upper_bound, inside

        obj = (0, 1, 0, 1, 0)
        cuts = [(1, -1, 0, -1, 0)]
        self.assertAlmostEqual(float(upper_bound(obj, cuts, [1])), 1)
        self.assertAlmostEqual(float(upper_bound((1, 3, 4, 0, 2), [], [])), 8)
        self.assertTrue(inside((1, 0, -1, 0), cuts))
        self.assertFalse(inside((1, 1, -1, 0), cuts))
        self.assertFalse(inside((1, 0, 1, 0), cuts))

    def test_summed_count_and_orbital_ratio_force_a_minimum_2s_supply(self):
        from .phase_distribution import minimum_two_s

        # A total of at least six and at least twice as many s as p require four s.
        self.assertEqual(minimum_two_s(6, 2), 4)
        self.assertEqual(minimum_two_s(F("0.00542"), F("1.54")), F(20867, 6350000))

    def test_incoherent_origin_tangent_and_square_corner(self):
        from .phase_distribution import feasible

        # A mixture of opposite phases can reach the origin. A fixed phase cannot.
        origin = [(0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        self.assertEqual(feasible(origin)[1], (0, 0))
        self.assertEqual(feasible([(-1, 1, 0)])[1], (1, 0))
        region, point = feasible([(-3, 4, 0), (-3, 0, 4)])
        self.assertTrue(region)
        self.assertIsNone(point)
        self.assertEqual(feasible([(-2, 1, 0)])[0], [])

    def test_forward_readout_encloses_the_allowed_disk_mixture(self):
        from .phase_distribution import feasible, count_bounds

        region, _ = feasible([(-1, 2, 0), (0, 0, 1), (0, 0, -1)])
        r = {"observed": 4.0, "printed_two_sd": 1.0, "inequalities": [[0, 2, 0]]}
        lo, hi = count_bounds(r, region)
        self.assertLessEqual(lo, F(4))
        self.assertGreaterEqual(hi, F(5))
        self.assertAlmostEqual(lo, 4)
        self.assertAlmostEqual(hi, 5)
