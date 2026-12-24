from fractions import Fraction as F
from unittest import TestCase

from foundations.local_dynamics.motion_phase.molecular_qutrit import (
    completion,
    cycle,
    records,
    uncertainty,
    witness,
)


class MolecularSpin(TestCase):
    def test_population_and_phase_frames(self):
        x = tuple(F(n, 100) for n in (33, 27, 3, 7, -4, 1, 6, -5))
        p, z = witness.logical(x)
        for route in ("A", "B"):
            pp, zz = records.components(witness.native(x, route), route)
            self.assertEqual(p, pp)
            self.assertTrue(all(z[pair] == value for pair, value in zz.items()))

    def test_pure_state_closes_each_missing_pair(self):
        # psi = (1, i, -1)/sqrt(3)
        p = (F(1, 3),) * 3
        z = {(0, 1): (0, -p[0]), (0, 2): (-p[0], 0), (1, 2): (0, -p[0])}
        for pair in records.PAIRS:
            observed = {k: v for k, v in z.items() if k != pair}
            self.assertEqual(
                completion.disk(p, observed, pair), completion.Disk(z[pair], 0)
            )

    def test_one_saturated_pair_closes_a_mixed_state(self):
        p = (F(1, 4), F(1, 4), F(1, 2))
        z = {(0, 1): (F(1, 4), 0), (1, 2): (0, F(1, 8))}
        self.assertEqual(
            completion.disk(p, z, (0, 2)), completion.Disk((0, F(1, 8)), 0)
        )
        self.assertGreater(p[1] * p[2] - F(1, 8) ** 2, 0)

    def test_zero_pivot_and_mixed_state_boundary(self):
        z = {(0, 1): (0, 0), (1, 2): (0, 0)}
        p = (F(1, 2), F(0), F(1, 2))
        self.assertEqual(completion.disk(p, z, (0, 2)).radius2, F(1, 4))
        z[0, 1] = (F(1, 100), 0)
        self.assertIsNone(completion.disk(p, z, (0, 2)).radius2)
        p = (F(1, 4), F(1, 2), F(1, 4))
        z = {(0, 1): (F(1, 4), 0), (1, 2): (0, F(1, 4))}
        d = completion.disk(p, z, (0, 2))
        self.assertEqual(d, completion.Disk((0, F(1, 8)), F(1, 64)))
        for v, accepted in [(F(1, 4), True), (F(251, 1000), False)]:
            self.assertIs(uncertainty.psd(p, {**z, (0, 2): (0, v)}), accepted)

    def test_full_archive_and_minimax_brackets(self):
        rows = records.calibrated()
        upper = witness.upper_bounds(rows)
        self.assertEqual(set(upper), set(records.STATES))
        for state, hi in upper.items():
            lo = witness.lower_bound(rows, state)
            self.assertLessEqual(lo, hi)
            self.assertLess(hi - lo, F(1, 100000))
        outputs = [v for k, rec in rows.items() if "QFT" in k for v in rec.values()]
        self.assertEqual(sorted(map(len, outputs)), [4] + [5] * 83)
        self.assertEqual(cycle.tail4(F(0), F(1)), F(1, 2))
