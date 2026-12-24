"""One-sided rational bounds for two oriented comparisons of the same profile.

Only the printed decimal outputs are rounded. The verification uses fractions.
"""
from fractions import Fraction as Q
from math import factorial

A, B = Q(19, 100), Q(3, 10)
EPS = Q(1, 100)
SCALE = 10**16


def down(x):
    return Q((x * SCALE) // 1, SCALE)


def up(x):
    return -down(-x)


def trig(x, first, last):
    # Alternating sine (first=1) and cosine (first=0) bounds on [0,0.3].
    return sum((-1)**j * x**(first+2*j) / factorial(first+2*j)
               for j in range(last+1))


def exp_lower(x):
    # Positive x. Include terms k=0,...,48.
    return down(sum(x**k / factorial(k) for k in range(49)))


def phi_lower(u):
    # arctan(tan(a/2) tanh(kappa*u)), kappa >= sin(a), u >= 0.
    z = exp_lower(2*K*u)
    w = down(T_MIN * (z-1)/(z+1))
    if not 0 <= w < 1:
        raise ArithmeticError("arctangent argument")
    return down(w - w**3/3 + w**5/5 - w**7/7)


K = down(trig(A, 1, 3))
T_MIN = down(trig(A/2, 1, 3) / trig(A/2, 0, 4))
T_MAX = up(trig(B/2, 1, 4) / trig(B/2, 0, 5))


def lower_drop(d, centred):
    if not 0 < d <= 1:
        raise ValueError("use a displacement in (0,1]")
    if not centred:
        # Bound the entire tail past distance 24.
        return Q(5, 3)*(phi_lower(d) - 2*T_MAX/exp_lower(48*K))
    # Bound the change at the opposite edge over [24-d/2,24+d/2].
    # k exp(-(48-d)k) decreases for k >= K.
    if K*(48-d) <= 1:
        raise ArithmeticError("tail monotonicity")
    tail = 4*T_MAX*K*d/exp_lower((48-d)*K)
    return Q(5, 3)*(2*phi_lower(d/2) - tail)


def decimal_lower(x):
    n = (x*10**12)//1
    return f"{n//10**12}.{n%10**12:012d}"


def verify():
    cases = [(Q(".68"), False, Q(".0001"), Q(".0202241")),
             (Q(".67"), True, Q(".000001"), Q(".020002"))]
    for d, centred, eta, claim in cases:
        drop = lower_drop(d, centred)
        print("D", d, "centred", centred, "drop >=", decimal_lower(drop),
              "after errors >=", decimal_lower(drop-2*eta))
        if not (drop > claim and drop - 2*eta > 2*EPS):
            raise ArithmeticError("insufficient guaranteed contrast")
    print("Both rational edge tests passed")


if __name__ == "__main__":
    verify()
