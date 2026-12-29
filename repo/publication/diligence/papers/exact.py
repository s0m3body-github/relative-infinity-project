"""An exact upper witness for the minimum signalling cost. All comparisons are rational."""

import json
from itertools import product
from math import isqrt, prod
from pathlib import Path
from flint import fmpq, fmpq_mat
import numpy as np
from . import bancal as b

# Basis 1,r,t,rt,h,rh,th,rth. Positive roots r²=2, t²=5, h²=10-2t.
N = 10**36


def box():
    u = isqrt(2 * N * N)
    v = isqrt(5 * N * N)
    w = isqrt(10 * N * N - 2 * N * (v + 1))
    z = isqrt(10 * N * N - 2 * N * v)
    for i in range(8):
        yield tuple(
            prod(a if i & (1 << k) else N for k, a in enumerate(edge))
            for edge in [(u, v, w), (u + 1, v + 1, z + 1)]
        )


BOX = list(box())


class E:
    def __init__(self, x):
        self.q = x if isinstance(x, list) else [x] + [0] * 7

    def __add__(self, y):
        if not isinstance(y, E):
            y = E(y)
        return E([a + c for a, c in zip(self.q, y.q)])

    __radd__ = __add__

    def __neg__(self):
        return E([-x for x in self.q])

    def __sub__(self, y):
        return self + -y

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, E):
            return E([a * y for a in self.q])
        result = [0] * 8
        for i, a in enumerate(self.q):
            if a:
                for j, c in enumerate(y.q):
                    if c:
                        k = i ^ j
                        both = i & j
                        f = a * c * (2 if both & 1 else 1) * (5 if both & 2 else 1)
                        if both & 4:
                            result[k] += 10 * f
                            result[k ^ 2] -= (10 if k & 2 else 2) * f
                        else:
                            result[k] += f
        return E(result)

    __rmul__ = __mul__

    def __eq__(self, y):
        return not any((self - y).q)

    def __pow__(self, p):
        if p != 2:
            raise ValueError("square only")
        return self * self

    def sign(self):
        if not any(self.q):
            return 0
        if sum(x * edge[int(x < 0)] for x, edge in zip(self.q, BOX)) > 0:
            return 1
        if sum(x * edge[int(x > 0)] for x, edge in zip(self.q, BOX)) < 0:
            return -1
        raise ArithmeticError("unresolved enclosure")

    def __float__(self):
        v = sum(fmpq(x) * a for x, (a, _) in zip(self.q, BOX)) / (N**3)
        return int(v.p) / int(v.q)


R, T, H = [E([int(i == k) for i in range(8)]) for k in (1, 2, 4)]


def state():
    # State times 60. Each effect is (scale I + sign (z Z + x X))/(2 scale).
    psi = [
        (tuple(map(int, k)), v)
        for k, v in zip(
            "0000 0011 0101 0110 1000 1011 1101 1110".split(),
            [17, 20, -15 * R, 6, 15, -30, -20, 30],
        )
    ]
    scale = (8, 2, 1, 1)
    f, g = 2 * (T - 1), (1 + T) * H
    directions = [
        [(-g, f), (f, g)],
        [(R, R), (R, -R)],
        [(1, 0), (0, -1)],
        [(-1, 0), (0, -1)],
    ]
    q = np.empty((2,) * 8, dtype=object)
    for k in b.bits(8):
        effects = []
        for i, s in enumerate(k[:4]):
            z, x = directions[i][s]
            sign = (-1) ** k[4 + i]
            effects.append(
                ((scale[i] + sign * z, sign * x), (sign * x, scale[i] - sign * z))
            )
        value = E(0)
        for u, a in psi:
            for v, c in psi:
                term = a * c
                for m, i, j in zip(effects, u, v):
                    term = term * m[i][j]
                value += term
        q[k] = value * fmpq(1, 60**2 * 16 * prod(scale))
    return q


def floor(q):
    result = (b.score(q) - 7) * fmpq(1, 16)
    if 2 * result != -b.witness(q):
        raise ValueError("two expressions for the lower bound differ")
    return result


def hint(q):
    return b.best(q.astype(float), return_basis=True)


def differences(p, i):
    a = p.sum(axis=4 + i)
    return np.take(a, 0, axis=i) - np.take(a, 1, axis=i)


def validate(q, basis):
    return reconstruct(q, basis, floor(q))


def reconstruct(q, basis, objective, *, mass=E(1)):
    """Verify all probabilities and TV inequalities at a common positive scale."""
    # Reconstruct a candidate using only integer row and column numbers.
    # A bad basis must fail before any claim of feasibility.
    if (
        objective.sign() < 0
        or mass.sign() <= 0
        or any(v.sign() < 0 for v in q.flat)
        or any(v != mass for v in q.sum(axis=(4, 5, 6, 7)).flat)
    ):
        raise ValueError("invalid input")
    if any(v != 0 for i in range(4) for v in differences(q, i).flat):
        raise ValueError("signalling target")
    cols = basis["columns"]
    n = len(cols)
    if not n or len(set(cols)) != n or not set(cols) <= set(range(256)):
        raise ValueError("invalid support")
    m = np.zeros(q.shape + (n,), dtype=int)
    for j, k in enumerate(cols):
        x, w, a, d, u, v, r, s = map(int, format(k, "08b"))
        for y, z in b.bits(2):
            m[x, y, z, w, a, (u, v)[y], (r, s)[z], d, j] = 1
    rows = []
    for i in (5, 6):
        rows.extend(
            l.tolist() + v.q
            for l, v in zip(m.sum(axis=i).reshape(-1, n), q.sum(axis=i).flat)
        )
    tv = []
    quiet = fmpq(*basis.get("quiet", [1, 1]))
    hide_pair = basis.get("hide_pair", False)
    if not 0 <= quiet <= 1:
        raise ValueError("invalid auxiliary bound")
    for i in (0, 3):
        delta = differences(m, i)
        for k in b.bits(3):
            pair = delta[k][0, 0, :, :] if i == 0 else delta[k][:, 0, 0, :]
            cap = objective if len(tv) // 4 in b.FORCED else objective * quiet
            for signs in product((-2, 2), repeat=2):
                rhs = E(0) if hide_pair and signs[0] == signs[1] else cap
                tv.append((np.array(signs) @ pair).tolist() + rhs.q)
    if not set(basis["faces"]) <= set(range(len(tv))):
        raise ValueError("invalid face")
    rows.extend(tv[j] for j in basis["faces"])
    reduced, rank = fmpq_mat(rows).rref()
    if rank != n or any(reduced[j, j] != 1 for j in range(n)):
        raise ValueError("inconsistent or incomplete basis")
    weights = [E([reduced[j, n + k] for k in range(8)]) for j in range(n)]
    if any(v.sign() < 0 for v in weights):
        raise ValueError("negative mixture")
    p = np.empty_like(q)
    for k in b.bits(8):
        p[k] = sum((weights[j] for j in np.flatnonzero(m[k])), E(0))
    if any(
        a != c for i in (5, 6) for a, c in zip(p.sum(axis=i).flat, q.sum(axis=i).flat)
    ):
        raise ValueError("marginal changed")
    if hide_pair:
        bc = p.sum(axis=(4, 7))
        if any(v != 0 for axis in (0, 3) for v in np.diff(bc, axis=axis).flat):
            raise ValueError("BC pair signals")
    # Check every triple directly, including B and C as potential senders.
    tight = 0
    contrast = 0
    for i in range(4):
        for delta in differences(p, i).reshape(-1, 8):
            change = sum(v * v.sign() for v in delta)
            slack = 2 * objective - change
            if slack.sign() < 0:
                raise ValueError("excess signalling")
            if i in (0, 3):
                if (
                    contrast not in b.FORCED
                    and (2 * objective * quiet - change).sign() < 0
                ):
                    raise ValueError("auxiliary bound exceeded")
                contrast += 1
            tight += int(slack == 0)
    if not tight or b.witness(p).sign() < 0:
        raise ValueError("bound not attained")
    return dict(
        verified=True,
        tight=tight,
        support=n,
        radical_coefficients=list(map(str, objective.q)),
        basis=basis,
    )


if __name__ == "__main__":
    q = state()
    basis = json.loads(Path(__file__).with_name("sharp.json").read_text())["basis"]
    print(json.dumps(validate(q, basis), indent=2))
