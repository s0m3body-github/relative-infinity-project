import unittest
from fractions import Fraction as F

from foundations.local_dynamics.motion_phase.diamond.orientation import model, present, rank, study


class SpinOrientation(unittest.TestCase):
    def test_projector_predictions_for_every_ideal_preparation(self):
        for prep in model.LABELS:
            row = {p: model.ideal(prep, p) for p in model.LABELS}
            for p in model.Z:
                self.assertEqual(model.z_from_y(row, p), row[p])
            self.assertEqual(model.physical_populations(row), [row[z] for z in model.Z])
            for p in model.H:
                self.assertEqual(model.h_from_y(row, p), row[p])

    def test_alternative_preparations_have_identical_full_nominal_density(self):
        for _, w in model.route_weights():
            for i in range(3):
                for j in range(3):
                    def element(label):
                        v = model.RAYS[label]
                        return F(v[i]*v[j], sum(x*x for x in v))

                    self.assertEqual(sum(a*element(s) for s, a in w.items()), 0)

    def test_cartesian_coordinates_and_equal_budget_opposite_dynamics(self):
        s = (F(1, 7), -F(1, 9), F(1, 6))
        q = [[F(n, 60) for n in r] for r in ((1, 3, 5), (3, -7, -2), (5, -2, 6))]
        self.assertEqual(present.moments(present.density(s, q)), (s, tuple(map(tuple, q))))
        for sign in (-1, 1):
            for wait in (-1, 1):
                self.assertEqual(present.quarter_cycle(sign, wait), (F(1, 2), F(1-sign*wait, 2)))

    def test_every_future_probe_bound(self):
        zeros = (0, 0, 0)
        # Difference diag(1/4, 1/4, -1/2) achieves trace distance 1/2.
        self.assertEqual(present.future_difference_bound_squared(
            (F(1, 4), F(1, 4), F(1, 2)), zeros, zeros), F(1, 4))
        small = (F(1, 100),)*3
        self.assertEqual(present.future_difference_bound_squared(small, small, small), F(1, 1000))

    def test_release_and_rank_certificates(self):
        data = model.measured()
        self.assertEqual(set(data), {(p, q) for p in model.LABELS for q in model.LABELS})
        self.assertTrue(all(0 <= v <= 1 for v in data.values()))
        floors = rank.certificates(data)
        self.assertGreater(floors[9], F(12, 1000)**2)
        self.assertGreater(floors[6], F(33, 1000)**2)
        for prep, y, h, ref in study.orientation(data):
            self.assertEqual(h, ref)
            self.assertGreater(h*y, 0)
