"""One-sided rational bounds for the history packing. No numerical field evolution."""
from fractions import Fraction as Q
from math import factorial


def lower_tanh(x):
    # e^(2x) is above every positive partial sum.
    e = sum((2*x)**k/factorial(k) for k in range(41))
    return (e-1)/(e+1)


def lower_tan(x):
    return (x - x**3/6)/(1 - x**2/2 + x**4/24)


def upper_tan(x):
    return (x - x**3/6 + x**5/120)/(1 - x**2/2)


def lower_sine(x):
    return x - x**3/6


def lower_near(d):
    # Both terms are nonnegative when the centre is in the aperture.
    if not 0 <= d <= 12:
        raise ValueError("outside near range")
    a = Q("0.19")
    def term(length):
        x = lower_tan(a/2)*lower_tanh(length*lower_sine(a))
        return x - x**3/3
    return Q(5, 3)*(term(12-d) + term(12+d))


def upper_far(d):
    # The arctangent is 1-Lipschitz. For d >= 15 it suffices to
    # maximize the tangent and minimize the decay rate separately.
    if d >= 15:
        a = Q("0.19")
    elif d == 14:
        # g(a) = tan(a/2) (1 - tanh(2 sin a)) increases on [0.19, 0.30].
        # Its logarithmic derivative is at least 1/a - 2 (1+2a).
        a = Q("0.30")
        if 1/a - 2*(1+2*a) <= 0:
            raise ArithmeticError("monotonicity")
    else:
        raise ValueError("unsupported far threshold")
    return Q(5, 3)*upper_tan(Q("0.15"))*(1-lower_tanh((d-12)*lower_sine(a)))


def verify():
    eta, epsilon = Q("0.005"), Q("0.01")
    for near, far, lo, hi in [(9, 15, "0.2395", "0.123"), (12, 14, "0.158", "0.119")]:
        lower, upper = lower_near(near), upper_far(far)
        if not (lower > Q(lo) and upper < Q(hi) and Q(lo)-Q(hi)-2*eta > 2*epsilon):
            raise ArithmeticError((near, far, float(lower), float(upper)))
        print("Distances", near, far, "near >", lo, "far <", hi,
              "contrast after errors >", float(Q(lo)-Q(hi)-2*eta))


if __name__ == "__main__":
    verify()
