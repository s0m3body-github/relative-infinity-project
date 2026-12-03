"""Finitary exponential toolkit, version 0.1.

All executable calculations use exact Python fractions and finite loops.
The accompanying addition-certificate theorem for x,y >= 0 uses only
finite binomial expansions, finite sums, finite induction and rational
inequalities; no completed infinite series is assumed.

The 'exp' in function names denotes a certified family of finite
polynomial enclosures, not a definition of an actually infinite object.
"""
from fractions import Fraction


def finite_poly(x: Fraction, n: int) -> Fraction:
    """S_n(x) = sum_{j=0}^n x^j/j!, computed exactly."""
    if x < 0 or n < 0:
        raise ValueError("finite_poly expects x >= 0 and n >= 0")
    term, partial = Fraction(1), Fraction(1)
    for j in range(1, n + 1):
        term *= x / j
        partial += term
    return partial


def finite_tail_cap(x: Fraction, n: int) -> Fraction:
    """Cap on *every finite later tail*, for n+2 > x >= 0.

    For every integer h >= 0,
    0 <= S_{n+h}(x) - S_n(x) <= cap(x,n).
    """
    if x < 0 or n < 0 or Fraction(n + 2) <= x:
        raise ValueError("requires x >= 0 and n+2 > x")
    first_omitted = Fraction(1)
    for j in range(1, n + 2):
        first_omitted *= x / j
    return first_omitted / (1 - x / (n + 2))


def exp_interval(x: Fraction, epsilon: Fraction):
    """Return finite rational interval refining the exponential family.

    x and epsilon must be rational; epsilon must be positive.
    x < 0 uses the reciprocal enclosure.
    Termination follows from successive term ratios <= 1/2
    after sufficiently many finitely computed terms.
    """
    x, epsilon = Fraction(x), Fraction(epsilon)
    if epsilon <= 0:
        raise ValueError("epsilon must be positive")
    if x == 0:
        return 0, Fraction(1), Fraction(1)
    u = abs(x)
    n = 0
    while Fraction(n + 2) <= u:
        n += 1
    while True:
        lo = finite_poly(u, n)
        hi = lo + finite_tail_cap(u, n)
        if x < 0:
            lo, hi = Fraction(1, hi), Fraction(1, lo)
        if hi - lo <= epsilon:
            return n, lo, hi
        n += 1


def addition_certificate_nonnegative(x, y, epsilon):
    """For x,y >= 0, produce a fully rational approximate addition-law proof.

    Certifies 0 <= S_n(x)*S_n(y)-S_n(x+y) <= tail_cap(x+y,n)
    <= epsilon; the proof by binomial expansion works for every n.
    """
    x, y, epsilon = Fraction(x), Fraction(y), Fraction(epsilon)
    if x < 0 or y < 0 or epsilon <= 0:
        raise ValueError("expects x,y >= 0, epsilon > 0")
    z = x + y
    n = 0
    while Fraction(n + 2) <= z:
        n += 1
    while finite_tail_cap(z, n) > epsilon:
        n += 1
    sx, sy, sz = finite_poly(x, n), finite_poly(y, n), finite_poly(z, n)
    product = sx * sy
    s2z = finite_poly(z, 2 * n)
    cap = finite_tail_cap(z, n)
    assert sz <= product <= s2z <= sz + cap
    return {"n": n, "x": x, "y": y, "epsilon": epsilon,
            "Sn_x": sx, "Sn_y": sy, "Sn_sum": sz,
            "product": product, "observed_difference": product-sz,
            "certificate_cap": cap}


if __name__ == "__main__":
    e = Fraction(1, 1_000_000)
    c = addition_certificate_nonnegative(Fraction(1, 8), Fraction(1, 8), e)
    print("finite exponential addition certificate:")
    for k, v in c.items():
        print(f"  {k}: {v}")
    n, lo, hi = exp_interval(Fraction(1, 8), e)
    print(f"\nexp interval x=1/8: n={n}; [{lo}, {hi}]; width={hi-lo}")
    for a in (Fraction(-3,2), Fraction(-1,8), Fraction(0), Fraction(3,2), Fraction(100)):
        n, lo, hi = exp_interval(a, e)
        assert 0 < lo <= hi and hi-lo <= e
        print(f"interval for x={a}: order {n}, width={float(hi-lo):.9g}")
