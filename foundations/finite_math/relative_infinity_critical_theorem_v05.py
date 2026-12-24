"""Relative Infinity Toolkit v0.5 — a finite critical-magnet theorem.

All theorem calculations use finite integer/rational arithmetic. No calls to
exp(), log(), calculus, numerical limits, or floating point are required.

For a rational-weight Curie–Weiss critical proxy with N >= 10 and
q = 2*N/(2*N-1), the one-measurement equilibrium tail satisfies

    Pr(|S/N| >= a) <= 10/(N*a**4)       (0 < a <= 1).

Consequently for R measurements (even dependent, if each has the specified
marginal law) and risk budget delta > 0, the explicit finite choice

    N = max(10, ceil(10*R/(delta*a**4)))

suffices. q is a rational upper envelope for the conventional critical
Boltzmann parameter, not identical to it.

Key lemma, established by a FINITE seventh-degree polynomial enclosure:
For N >= 2, integer 0 <= r <= N-1, and q = 2*N/(2*N-1),

   (q**(4*r)-1)/(q**(4*r)+1) <= (1+1/N)*r/N - (r/N)**3/5.

Proof outline:
  z=2*r/(2*N-1), 0<=z<1, q=1+1/(2*N-1)
  q**(4*r) <= sum((2*z)**j/j!, j=0..4*r) <= B(z),
  B(z)=sum((2*z)**j/j!, j=0..6) + (4/3)*(2*z)**7/7!.

  Put f(z)=z-z**3/5. The exact polynomial identity is

  (1+f(z)) - (1-f(z))*B(z)
   = (2*z**3/4725) * (630+630*z-210*z**3-185*z**4
                      -46*z**5-42*z**6-16*z**7) >= 0.

  For 0<=z<=1 the negative coefficients sum to only 499,
  so the bracket >= 131+630*z. Therefore the conditional spin bias is
  at most f(z) <= (1+1/N)*(r/N) - (r/N)**3/5.

Finite expectation identities then give
  E[sum_i (S-s_i)**4] <= 5*N**3*(N+1+1/N).
  sum_i (S-s_i)**4
    = (N-4)*S**4 + (6*N-4)*S**2 + N.
Thus for N>=10, E[(S/N)**4] <= 10/N, and the event-probability
bound follows by summing only a finite collection of nonnegative weights.

The result concerns the observable |S/N| above a threshold in an equilibrium
zero-field model. It is NOT a theorem about all physical observables, all
critical phenomena, or a physically justified minimum measurement precision.
"""

from fractions import Fraction
from math import comb, factorial


def as_fraction(value):
    if isinstance(value, float):
        raise TypeError("Use rational input (e.g. Fraction(3, 4) or '0.75')")
    return Fraction(value)


def ceil_rational(x):
    x = Fraction(x)
    return -((-x.numerator) // x.denominator)


def guaranteed_spins(threshold, observations, risk):
    a, delta = as_fraction(threshold), as_fraction(risk)
    if not isinstance(observations, int) or observations < 1:
        raise ValueError("observations must be a positive integer")
    if not (0 < a <= 1 and 0 < delta <= 1):
        raise ValueError("require 0 < threshold <= 1 and 0 < risk <= 1")
    return max(10, ceil_rational(Fraction(10 * observations, 1) /
                                 (delta * a ** 4)))


def fourth_moment_upper_bound(n):
    """The sharper theorem bound, valid for n >= 5, on E[(S/N)^4]."""
    if not isinstance(n, int) or n < 5:
        raise ValueError("n >= 5 required")
    return Fraction(5, 1) * (n + 1 + Fraction(1, n)) / (n * (n - 4))


def elementary_polynomial_certificate(z):
    """Checks the finite algebraic identity used in the conditional bias lemma."""
    z = as_fraction(z)
    if not 0 <= z <= 1:
        raise ValueError("z must lie in [0,1]")
    B = sum((2*z)**j/Fraction(factorial(j), 1) for j in range(7))
    B += Fraction(4,3)*(2*z)**7/Fraction(factorial(7), 1)
    f = z - z**3/5
    gap = (1+f)-(1-f)*B
    polynomial = (630 + 630*z - 210*z**3 - 185*z**4
                  - 46*z**5 - 42*z**6 - 16*z**7)
    certificate = Fraction(2, 4725)*z**3*polynomial
    assert gap == certificate
    assert polynomial >= 131 + 630*z
    return gap


def conditional_bias(n, r):
    """Exact rational conditional magnetization with r other spins summed."""
    if not isinstance(n, int) or n < 2 or not isinstance(r, int) or abs(r)>n-1:
        raise ValueError("n >= 2 and |r| <= n-1 required")
    q = Fraction(2*n, 2*n-1)
    if r < 0:
        return -conditional_bias(n, -r)
    power = q ** (4*r)
    return (power-1)/(power+1)


def verify_bias_instance(n, r):
    if not 0 <= r <= n-1:
        raise ValueError("require 0 <= r <= n-1")
    z = Fraction(2*r, 2*n-1)
    elementary_polynomial_certificate(z)
    t = Fraction(r,n)
    bound = (1+Fraction(1,n))*t-t**3/5
    actual = conditional_bias(n,r)
    assert actual <= bound
    return actual, bound


def exact_model_moments_and_tail(n, threshold):
    """Exponential-cost exact finite enumeration for SMALL n, for validation."""
    a = as_fraction(threshold)
    if not isinstance(n, int) or n < 2 or not (0<a<=1):
        raise ValueError("n>=2 and 0<a<=1 required")
    q = Fraction(2*n, 2*n-1)
    denominator = 0
    numerator_tail = 0
    numerator_fourth = 0
    for k in range(n+1):
        s = 2*k - n
        weight = comb(n,k) * q ** (s*s)
        denominator += weight
        numerator_fourth += weight*s**4
        if abs(s)*a.denominator >= n*a.numerator:
            numerator_tail += weight
    p = Fraction(numerator_tail, denominator)
    fourth = Fraction(numerator_fourth, denominator*n**4)
    if n >= 10:
        assert fourth <= fourth_moment_upper_bound(n)
        assert fourth <= Fraction(10,n)
        assert p <= min(Fraction(1),Fraction(10,n)/a**4)
    return p, fourth


def run_self_tests():
    assert guaranteed_spins('0.75', 10, '0.01') == 31605
    assert guaranteed_spins('0.1', 1000, '0.01') == 10_000_000_000
    for n in (5, 10, 20, 30):
        for r in range(n):
            verify_bias_instance(n, r)
    for n in (10, 14, 20, 30):
        p, fourth = exact_model_moments_and_tail(n, Fraction(3,4))
        print(f'N={n}: P(|m|>=3/4)={float(p):.7g}; '
              f'E[m^4]={float(fourth):.7g}; '
              f'guarantee E[m^4]<={float(Fraction(10,n)):.7g}')
    print('Example guaranteed N:', guaranteed_spins('0.75',10,'0.01'))
    print('All finite exact-rational self-tests passed.')


if __name__ == '__main__':
    run_self_tests()
