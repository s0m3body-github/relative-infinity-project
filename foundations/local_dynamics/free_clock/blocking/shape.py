"""One-edge control with a disphenoid outer ring at fixed mean squared rod length."""

from fractions import Fraction as Q
from .interval import PI, atan, box, panels, point


def acos(c):
    # Two half-angle identities keep the arctangent series below sqrt(2)-1.
    t = c / (1 + (1 - c.square()).sqrt())
    return PI / 2 - 4 * atan(t / (1 + (1 + t.square()).sqrt()))


def terms(s, edges):
    # Each outer tetrahedral face sees the same three squared rod lengths.
    a = Q(sum(edges) ** 2 - 2 * sum(d * d for d in edges), 4)
    det = a * s - Q(edges[0] * edges[1] * edges[2], 4)
    vol = det.sqrt()
    bv = (vol + (s - 1) * a / vol) / 6
    bp = (3 * a / vol - (s - 1) * a * a / (vol * det)) / 12
    delta = 2 * PI
    dp = point(0)
    for i, d in enumerate(edges):
        e, f = edges[(i + 1) % 3], edges[(i + 2) % 3]
        le, lf = s - Q(e, 4), s - Q(f, 4)
        norm = (e * f * le * lf).sqrt()
        slope = Q(e + f - d, 2)
        c = (s * slope - Q(e * f, 4)) / norm
        cp = slope / norm - c * (1 / le + 1 / lf) / 2
        delta -= acos(c)
        dp += cp / (1 - c.square()).sqrt()
    scale = 2 * (2 * s - 1) / s.sqrt()
    angular = scale * delta
    derivative = (4 - (2 * s - 1) / s) * delta / s.sqrt() + scale * dp
    return angular, bv, derivative, bp


def solve(edges, lam, mu):
    low, high = Q(3), Q(16, 5)
    for s in panels(low, high, 16):
        _, _, ap, bp = terms(s, edges)
        assert (ap - lam * bp).lo > 0

    def balance(s):
        a, b, _, _ = terms(point(s), edges)
        return a - lam * b - 8 * PI * mu

    assert balance(low).hi < 0 and balance(high).lo > 0
    for _ in range(52):
        middle = (low + high) / 2
        val = balance(middle)
        if val.hi < 0:
            low = middle
        elif val.lo > 0:
            high = middle
        else:
            break
    return 2 * (box(low, high) - 1).sqrt()


def compare():
    out = []
    s0 = point(Q(49, 16))
    a, b, _, _ = terms(s0, (8, 8, 8))
    shared = a / b
    for edges in ((8, 8, 8), (6, 8, 10)):
        a, b, _, _ = terms(s0, edges)
        lam = a / b
        loaded = solve(edges, lam, Q(1, 25))
        # The calibration at s0 is exact by construction. At the shared regular
        # coefficient the distorted ring needs its own unconstrained empty solve.
        empty = 2 * (s0 - 1).sqrt() if edges == (8, 8, 8) else solve(edges, shared, 0)
        fixed = solve(edges, shared, Q(1, 25))
        out.append(
            dict(
                opposite_squared_lengths=edges,
                matched_lambda=lam.strings(),
                matched_loaded_clock=loaded.strings(),
                fixed_empty_clock=empty.strings(),
                fixed_loaded_clock=fixed.strings(),
                fixed_change=(fixed - empty).strings(),
            )
        )
    return out


if __name__ == "__main__":
    import json

    print(json.dumps(compare(), indent=2))
