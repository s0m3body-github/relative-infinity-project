"""Relative-infinity finite rational toolkit, version 0.2.

Allowed computational primitives: integer arithmetic, exact rational arithmetic,
finite sums/products, comparisons, and terminating loops.

Outputs are *finite certificates*: any later finite truncation of the same
series family is enclosed by the rational bounds. This code does not assume
that a completed infinite real-valued function exists. Correspondence with
conventional exp/log functions is a separate classical theorem.

Theorems used (all statements about finite integers and rationals):
  (1) finite geometric sum and finite binomial theorem;
  (2) factorial term-ratio bound;
  (3) induction on finite calculation length;
  (4) rational Archimedean inequalities to prove termination.
"""

from fractions import Fraction


def polynomial_exp(x, n):
    """Finite rational S_n(x) = sum_{j=0}^n x^j/j!, x>=0."""
    x = Fraction(x)
    if x < 0 or n < 0:
        raise ValueError("requires x>=0, n>=0")
    term = result = Fraction(1)
    for j in range(1, n+1):
        term *= x / j
        result += term
    return result


def exp_tail_bound(x, n):
    """Every finite extension S_{n+h}-S_n lies in [0, bound]."""
    x = Fraction(x)
    if x < 0 or n < 0 or n+2 <= x:
        raise ValueError("requires x>=0, n>=0, n+2>x")
    term = Fraction(1)
    for j in range(1, n+2):
        term *= x / j
    return term / (1 - x/Fraction(n+2))


def exp_interval(x, epsilon):
    """Certified rational enclosure of the finite exponential family."""
    x, epsilon = Fraction(x), Fraction(epsilon)
    if epsilon <= 0:
        raise ValueError("epsilon must be positive")
    if x == 0:
        return {"order": 0, "low": Fraction(1), "high": Fraction(1)}
    a = abs(x)
    n = 0
    while n+2 <= a:
        n += 1
    while True:
        low = polynomial_exp(a, n)
        high = low + exp_tail_bound(a, n)
        if x < 0:
            low, high = Fraction(1, high), Fraction(1, low)
        if high-low <= epsilon:
            return {"order": n, "low": low, "high": high}
        n += 1


def _log_atanh_interval(y, terms):
    """Finite enclosure of 2*sum y^(2j+1)/(2j+1), for 0<=y<=1/3.

    With `terms` included, every finite further sum lies within the interval.
    """
    y = Fraction(y)
    if not (0 <= y <= Fraction(1,3)) or terms < 0:
        raise ValueError("requires 0<=y<=1/3, terms>=0")
    result = Fraction(0)
    term = y
    for j in range(terms):
        result += 2*term/Fraction(2*j+1)
        term *= y*y
    bound = 2*term / (Fraction(2*terms+1) * (1-y*y))
    return result, result+bound


def log_interval(z, epsilon):
    """Certified finite log-like interval for z>0 rational.

    Unique finite range reduction z or 1/z = 2^k*w, 1<=w<2,
    followed by rational atanh polynomials for 2 and w.
    No conventional logarithm is evaluated or assumed.
    """
    z, epsilon = Fraction(z), Fraction(epsilon)
    if z <= 0 or epsilon <= 0:
        raise ValueError("requires z>0, epsilon>0")
    if z == 1:
        return {"terms": 0, "low": Fraction(0), "high": Fraction(0)}
    negative = (z < 1)
    v = Fraction(1,z) if negative else z
    k = 0
    while v >= 2:
        v /= 2
        k += 1
    # v is now in [1,2), hence y_v in [0,1/3).
    y_v = (v-1)/(v+1)
    m = 0
    while True:
        lo2, hi2 = _log_atanh_interval(Fraction(1,3), m)
        lov, hiv = _log_atanh_interval(y_v, m)
        lo, hi = k*lo2 + lov, k*hi2 + hiv
        if hi-lo <= epsilon:
            if negative:
                lo, hi = -hi, -lo
            return {"terms": m, "low": lo, "high": hi, "power_of_two": k}
        m += 1


def finite_exp_addition_certificate(x, y, epsilon):
    """Certifies |S_n(x)S_n(y)-S_n(x+y)| <= epsilon, x,y>=0."""
    x, y, epsilon = Fraction(x), Fraction(y), Fraction(epsilon)
    if x < 0 or y < 0 or epsilon <= 0:
        raise ValueError("requires x,y>=0 and epsilon>0")
    z = x+y
    n = 0
    while n+2 <= z:
        n += 1
    while exp_tail_bound(z, n) > epsilon:
        n += 1
    difference = polynomial_exp(x,n)*polynomial_exp(y,n) - polynomial_exp(z,n)
    cap = exp_tail_bound(z,n)
    assert Fraction(0) <= difference <= cap <= epsilon
    return {"order": n, "difference": difference, "max_error": cap}


def finite_exp_derivative_certificate(x, epsilon):
    """Certify a finite forward difference at x>=0 is near S_n(x).

    Q = [S_n(x+h)-S_n(x)]/h, h rational > 0.
    For 0<h<=1/2, n>=2 and n+2>x+h:
       |Q-S_n(x)| <= S_n(x)*h/[2(1-h/3)] + exp_tail_bound(x+h,n)/h.

    This is NOT a definition involving a limit. It certifies a finite
    secant calculation as an epsilon-accurate derivative surrogate.
    """
    x, epsilon = Fraction(x), Fraction(epsilon)
    if x < 0 or epsilon <= 0:
        raise ValueError("requires x>=0, epsilon>0")
    k = 0
    while k+2 <= x:
        k += 1
    uniform_upper = polynomial_exp(x,k) + exp_tail_bound(x,k)
    h = Fraction(1,2)
    while uniform_upper*h/(2*(1-h/Fraction(3))) > epsilon/Fraction(2):
        h /= 2
    n = 2
    while n+2 <= x+h:
        n += 1
    while exp_tail_bound(x+h,n)/h > epsilon/Fraction(2):
        n += 1
    ref = polynomial_exp(x,n)
    quotient = (polynomial_exp(x+h,n)-ref)/h
    cap = ref*h/(2*(1-h/Fraction(3))) + exp_tail_bound(x+h,n)/h
    assert abs(quotient-ref) <= cap <= epsilon
    return {"order":n, "step":h, "finite_secant":quotient,
            "finite_reference":ref, "observed_difference":abs(quotient-ref),
            "certified_error":cap}


def critical_four_spin_probability(epsilon):
    """Finite magnet example: probability of |m_4|>=1/2 at alpha=1.

    q is represented by certified positive rational interval for the
    exponential family at 1/8; since Z(q)=6+8q^4+2q^16 is increasing,
    the probability p(q)=1-6/Z(q) is increasing for all q>0.
    """
    epsilon = Fraction(epsilon)
    if epsilon <= 0:
        raise ValueError("epsilon must be positive")
    q_epsilon = epsilon

    def p(q):
        z = 6 + 8*q**4 + 2*q**16
        return 1-Fraction(6,z)

    while True:
        qcert = exp_interval(Fraction(1,8),q_epsilon)
        lo, hi = p(qcert['low']), p(qcert['high'])
        if hi-lo <= epsilon:
            return {"low": lo, "high": hi, "q_order": qcert['order'],
                    "q_low": qcert['low'], "q_high": qcert['high']}
        q_epsilon /= 2


if __name__ == '__main__':
    tests = [
        ("exponential x=1/8", exp_interval(Fraction(1,8), Fraction(1,10**6))),
        ("logarithm z=2", log_interval(2, Fraction(1,10**6))),
        ("logarithm z=3/2", log_interval(Fraction(3,2),Fraction(1,10**6))),
        ("logarithm z=1/2", log_interval(Fraction(1,2),Fraction(1,10**6))),
        ("addition x=y=1/8",finite_exp_addition_certificate(Fraction(1,8),Fraction(1,8),Fraction(1,10**6))),
        ("derivative x=1/8",finite_exp_derivative_certificate(Fraction(1,8),Fraction(1,1000))),
        ("four-spin magnet probability",critical_four_spin_probability(Fraction(1,10**6))),
    ]
    for label, result in tests:
        print(label)
        for key,value in result.items():
            if isinstance(value,Fraction):
                print(f'  {key}: {float(value):.12g} (exact rational)')
            else:
                print(f'  {key}: {value}')
        if 'low' in result:
            assert result['high']-result['low'] <= Fraction(1,10**6)
    print('All exact-rational assertions passed.')
