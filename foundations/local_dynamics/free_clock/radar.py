"""One material clock and freely falling reflectors on constant directional tides."""

from fractions import Fraction as F

from gravity.static_fields.finite_gravity import rational
from gravity.rotating_source.moments import rounded

GRID = 10**30
LIMIT = F(1, 4)


def sine_over_argument(q):
    """S_k(t)/t, q=k*t^2. The signed power series works on both branches."""
    term = value = F(1)
    for n in range(1, 15):
        term = term * q / ((2 * n) * (2 * n + 1))
        value += term
    tail = 2 * abs(term * q) / (30 * 31)
    return rounded((value - tail, value + tail), GRID)


def optical_integral(q, y):
    # Integral from zero to y of 1/(1-q v^2). Round interval endpoints outward.
    z = q * y * y
    if abs(z) >= F(1, 3):
        raise ValueError("Increase the order or shorten the clock interval")
    acc = F(1, 101)
    lo = hi = acc
    for j in range(49, -1, -1):
        a, b = sorted((z * lo, z * hi))
        lo, hi = rounded((F(1, 2 * j + 1) + a, F(1, 2 * j + 1) + b), GRID)
    margin = y * abs(z) ** 51 / (103 * (1 - abs(z)))
    return rounded((y * lo - margin, y * hi + margin), GRID)


def clock_factor(q, sign):
    q = rational(q)
    if sign not in (-1, 1):
        raise ValueError("Choose the forward or inverse clock identity")
    if abs(q) > LIMIT:
        raise ValueError(
            "Certified branch requires |k| times the squared interval <= 1/4"
        )
    if not q:
        return F(1), F(1)
    lower, upper = sine_over_argument(sign * q)
    return optical_integral(q, lower)[0], optical_integral(q, upper)[1]


def returns(k, optical_roundtrip):
    """First and second immediate echo times. optical_roundtrip = 2L/c at release."""
    k, u = map(rational, (k, optical_roundtrip))
    if u <= 0:
        raise ValueError("Use a positive initial light time")

    def time(s):
        return tuple(v * s for v in clock_factor(k * s * s, -1))

    if abs(k) * (2 * u) ** 2 <= LIMIT:
        return time(u), time(2 * u)

    def double(elapsed):
        lo, hi = elapsed
        q0, q1 = sorted((k * lo**2, k * hi**2))
        return 2 * lo * clock_factor(q0, 1)[0], 2 * hi * clock_factor(q1, 1)[1]

    first = double(time(u / 2))
    return first, double(first)


def inverse_ratio(value):
    lo, hi = -LIMIT, LIMIT
    if value < clock_factor(lo, 1)[0] or value > clock_factor(hi, 1)[1]:
        raise ValueError("Measured ratio outside this constant-tide clock family")
    for _ in range(50):
        mid = (lo + hi) / 2
        a, b = clock_factor(mid, 1)
        if b < value:
            lo = mid
        elif a > value:
            hi = mid
        else:
            # On this compact branch the derivative of the integral exceeds 1/10.
            return max(lo, mid - 10 * (b - a)), min(hi, mid + 10 * (b - a))
    return lo, hi


def infer_tide(first, second):
    t0, t1 = map(rational, first)
    u0, u1 = map(rational, second)
    if not (0 < t0 <= t1 < u0 <= u1):
        raise ValueError("Use disjoint positive clock intervals in increasing order")
    low, high = u0 / (2 * t1), u1 / (2 * t0)
    branch_low, branch_high = clock_factor(-LIMIT, 1), clock_factor(LIMIT, 1)
    if low > branch_high[1] or high < branch_low[0]:
        raise ValueError("Both clock readings exclude the certified branch")
    q0 = -LIMIT if low <= branch_low[1] else inverse_ratio(low)[0]
    q1 = LIMIT if high >= branch_high[0] else inverse_ratio(high)[1]
    endpoints = [q / t**2 for q in (q0, q1) for t in (t0, t1)]
    return min(endpoints), max(endpoints)


def hidden_clock(eps):
    """T(s)=s+eps*s³*(s-1)*(s-2) for normalized optical times 0 through 2."""
    eps = rational(eps)
    if 200 * abs(eps) >= 1:
        raise ValueError("Time orientation must be certified on the entire record")

    def time(s):
        return s + eps * s**3 * (s - 1) * (s - 2)

    return dict(
        returns=(time(1), time(2)),
        initial_scale=1,
        initial_rate=0,
        initial_tide=12 * eps,
        minimum_scale=1 - 200 * abs(eps),
    )


def exterior_error(mass, radius, half_spacing, G=1):
    """Projection of finite-baseline axial acceleration gradient minus the point tide."""
    m, r, b, g = map(rational, (mass, radius, half_spacing, G))
    if not (0 <= b < r and m >= 0 and g > 0):
        raise ValueError(
            "The whole measured segment must be inside the source-free ball"
        )
    q2 = (b / r) ** 2
    return g * m / r**3 * q2 * (4 / (1 - q2) + 2 * q2 / (1 - q2) ** 2)


def predict_third(x_echoes, y_echoes, first_z, trace=0):
    """Enclose the third-axis second echo given two axial pairs and the tidal trace."""
    x0, x1 = infer_tide(*x_echoes)
    y0, y1 = infer_tide(*y_echoes)
    t0, t1 = map(rational, first_z)
    k0, k1 = rational(trace) - x1 - y1, rational(trace) - x0 - y0
    q = [k * t * t for k in (k0, k1) for t in (t0, t1)]
    return 2 * t0 * clock_factor(min(q), 1)[0], 2 * t1 * clock_factor(max(q), 1)[1]


def code_budget():
    """Worst-case bound over all first echo times through T, given |k|T² <= 1/4."""
    ymax, dymax = F(21, 20), F(7, 40)
    denominator = 1 - LIMIT * ymax**2
    slope = dymax / denominator + ymax**3 / (3 * denominator**2)
    width = clock_factor(LIMIT, 1)[0] - clock_factor(-LIMIT, 1)[1]
    return dict(
        minimum_width=width,
        derivative_bound=slope,
        max_abs_ratio_error=slope / 1024 + F(1, 10**24),
    )


def encode_tide(q_at_T):
    q = rational(q_at_T)
    if abs(q) > LIMIT:
        raise ValueError("Tidal encoding requires |k| T² <= 1/4")
    return min(255, int((q + LIMIT) * 512))


def decode_ratio(code, first_over_T):
    f = rational(first_over_T)
    if not isinstance(code, int) or not 0 <= code <= 255 or not 0 < f <= 1:
        raise ValueError("Use one byte and a first echo in (0,T]")
    mid = -LIMIT + F(2 * code + 1, 1024)
    lo, hi = clock_factor(mid * f * f, 1)
    margin = f * f / 1024  # The analytic derivative bound is strictly below one.
    return lo - margin, hi + margin
