"""Exact eight-cell calibration test along a constant-volume variation."""

from fractions import Fraction as F
from functools import lru_cache


def numerator(x):
    """Multiply the projected vacuum force / sqrt(K) by (2s-4)^4 H^3."""
    a = F(-33, 16)
    d = (a + x - 1) / 2
    s = x - d * d / a
    z = s - 4
    b = 2 * s - 4
    kx = 3 * d - 3 * a
    ka = 3 * d - (3 * x - 8)
    da, dx = kx, -ka
    dd = (da + dx) / 2
    side = d * d - a * (x - 2)
    H = 2 * (3 * x - 8) * side
    dH = 6 * dx * side + 2 * (3 * x - 8) * (2 * d * dd - da * (x - 2) - a * dx)
    rotation = (
        16 * da / (3 * a) * (4 * b**3 - 4 * z * z * b - 12 * z**3 + 9 * z * b * b)
    )
    boost = -8 * d * dx * (H + 8 * d * d) * H - 256 * d * d * (x - 2) * (
        2 * dd * H - d * dH
    )
    return rotation * H**3 + 6 * boost * b**4


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def remainder(a, b):
    r = a[:]
    while r and len(r) >= len(b):
        mult = r[-1] / b[-1]
        shift = len(r) - len(b)
        for i, v in enumerate(b):
            r[i + shift] -= mult * v
        trim(r)
    return r


@lru_cache(maxsize=1)
def certificate():
    # The cleared terms have degrees at most 16 in x. Recover the exact
    # polynomial in u=x-8/3 via the forward differences, in the power basis.
    x0 = F(8, 3)
    values = [numerator(x0 + n) for n in range(18)]
    poly = [F(0)] * 17
    basis = [F(1)]
    for j in range(17):
        for i, b in enumerate(basis):
            poly[i] += values[0] * b
        values = [b - a for a, b in zip(values, values[1:])]
        basis = [(x - j * y) / (j + 1) for x, y in zip([F(0), *basis], [*basis, F(0)])]
    assert values == [0]
    poly = trim(poly)
    system = [poly, [i * v for i, v in enumerate(poly)][1:]]
    while system[-1]:
        r = remainder(system[-2], system[-1])
        if not r:
            break
        system.append([-v / abs(r[-1]) for v in r])

    def signs(at_zero):
        # One-sided limit at u=0+ also handles a polynomial with a zero endpoint.
        signs = [next(v for v in p if v) if at_zero else p[-1] for p in system]
        return sum((a > 0) != (b > 0) for a, b in zip(signs, signs[1:]))

    left, right = signs(True), signs(False)
    assert left == right
    return dict(
        degree=len(poly) - 1,
        sturm_zero_plus=left,
        sturm_infinity=right,
        calibration_roots=left - right,
    )


if __name__ == "__main__":
    print(certificate())
