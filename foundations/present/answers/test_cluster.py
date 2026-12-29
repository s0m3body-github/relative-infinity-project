from fractions import Fraction as F
from itertools import product
from math import sqrt
import unittest

from .cluster import SETTINGS, ORDERS, record, handed, law, mix, virtual, verify
from .pair import INPUTS


def projector_coefficients(t, o):
    """Return the coefficients of 1 and 1/sqrt(2) in one Born probability.

    The ket signs are those of CZ_AB CZ_BC CZ_CD |++++>. Each effect has
    denominator two. Only the non-identity term at B needs a radical.
    """
    x, y, z, w = t
    signs = [(-1) ** v for v in o]

    def phase(k):
        a, b, c, d = k
        return (-1) ** (a * b + b * c + c * d)

    constant = radical = 0
    for left, right in product(SETTINGS, repeat=2):
        value = phase(left) * phase(right)
        for site, axis in ((0, "XZ"[x]), (2, "ZX"[z]), (3, "XZ"[w])):
            same = int(left[site] == right[site])
            op = 1 - same if axis == "X" else same * (-1) ** left[site]
            value *= same + signs[site] * op
        same = int(left[1] == right[1])
        constant += value * same
        radical += value * signs[1] * (same * (-1) ** left[1] + (1 - same) * (-1) ** y)
    return F(constant, 256), F(radical, 256)


class Cluster(unittest.TestCase):
    def test_all_order_pairs(self):
        rows = [verify(t) for t in SETTINGS]
        self.assertEqual(sum(r["blocks"] for r in rows), 2688)
        self.assertEqual(
            [sum(r["changed"][i] for r in rows) // 8 for i in range(4)], [5, 5, 3, 3]
        )
        for r in rows:
            self.assertEqual(r["fixedPairChanges"], r["maxPair"])
            self.assertEqual(r["maxPair"], 8)

    def test_complete_projector_table(self):
        from repo.publication.diligence.papers.scope import cluster

        reference = cluster()
        for t, o in product(SETTINGS, repeat=2):
            constant, radical = projector_coefficients(t, o)
            self.assertEqual(law(t, o, 0, 1), constant)
            self.assertEqual(law(t, o, 1, 1) - constant, radical)
            self.assertAlmostEqual(
                reference[t + o], constant + radical / sqrt(2), delta=1e-14
            )

    def test_noise_separates_the_two_costs(self):
        from .cluster import weights
        from repo.publication.diligence.papers.scope import cluster, solve

        visibility = 0.8
        r = visibility / sqrt(2)
        q = visibility * cluster() + (1 - visibility) / 16
        self.assertAlmostEqual(solve(q)[0], 0)
        p = (1 + visibility) / 2
        required = 2 * r - p
        self.assertGreater(required, 0)
        self.assertAlmostEqual(weights(r, visibility)[-1], required)
        for g in (0, 1):
            score = 0.0
            for x, y in INPUTS:
                context = q[x, y, 0, 0, :, :, g, g]
                self.assertAlmostEqual(context.sum(), p / 2)
                score += (
                    sum(
                        (-1) ** (a + b + x * g + x * y) * context[a, b]
                        for a, b in INPUTS
                    )
                    / context.sum()
                )
            self.assertAlmostEqual(p * (score - 2) / 8, required / 4)

    def test_decoding(self):
        self.assertEqual(sum(virtual(t) == (1, 0) for t in SETTINGS), 3)
        for t in SETTINGS:
            i, y = virtual(t)
            for out in SETTINGS:
                terms = [
                    law(t, out, r, v)
                    for r, v in ((1, 1), (F(1, 2), 1), (0, 1), (0, -1))
                ]
                self.assertGreaterEqual(min(terms), 0)

    def test_no_later_input(self):
        for fault, seed in product(INPUTS, product(range(2), repeat=3)):
            base = handed(fault, seed)
            prefixes = {}
            for order, t in product(ORDERS, SETTINGS):
                out = record(base, t, order, True)
                for n in range(1, 4):
                    key = tuple((j, t[j]) for j in order[:n])
                    answers = tuple(out[j] for j in order[:n])
                    self.assertEqual(prefixes.setdefault(key, answers), answers)

    def test_noise_decomposition(self):
        from .cluster import weights

        for r, v in (
            (F(0), F(0)),
            (F(1, 2), F(1)),
            (F(3, 5), F(4, 5)),
            (F(2, 5), F(4, 5)),
            (F(1), F(1)),
        ):
            parts = weights(r, v)
            self.assertEqual(sum(parts), 1)
            self.assertGreaterEqual(min(parts), 0)
            self.assertEqual(parts[-1], max(0, 2 * r - (1 + v) / 2))
            for t, o in product(SETTINGS, repeat=2):
                terms = [
                    law(t, o, s, z) for s, z in ((0, -1), (0, 1), (F(1, 2), 1), (1, 1))
                ]
                self.assertEqual(
                    sum(p * q for p, q in zip(parts, terms)), law(t, o, r, v)
                )

    def test_endpoints(self):
        for order in ORDERS:
            for t in ((1, 1, 0, 0), (0, 1, 1, 1), (1, 0, 1, 1)):
                for fault in INPUTS:
                    hist = mix(t, order, fault)
                    self.assertEqual(
                        [F(hist.get(o, 0), 8) for o in SETTINGS],
                        [law(t, o, 1, 1) for o in SETTINGS],
                    )
