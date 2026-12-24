"""Finite enclosures of the first variation of a kicked shell, its central echo and a vacuum cut."""

from fractions import Fraction as F
from functools import cache
from math import comb

from foundations.finite_math.relative_infinity_exponential import exp_interval
from foundations.finite_math.two_body_echo.radial import log_bounds
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

from .. import shell

WIDTH = F(1, 16)
CUT = F(33, 32)
PRECISION = F(1, 10**23)
DEGREE = 9


def load():
    return shell.equal_load(None)


def pulse(elapsed):
    s = rational(elapsed) / WIDTH
    return 30 * s * s * (1 - s) ** 2 if 0 <= s <= 1 else F(0)


def magnitude(x):
    return max(abs(x.low), abs(x.high))


def plus_error(x, radius):
    return x + I(-radius, radius)


def exp(x):
    return I(exp_interval(x.low, PRECISION)[1], exp_interval(x.high, PRECISION)[2])


@cache
def kernel_integral(w):
    """Integral of log(4/[u(2-u)])-1 from zero to w, continuous at the singular endpoint."""
    if not w:
        return I(0)

    def log(t):
        return I(*log_bounds(t, PRECISION))

    return w * (2 * log(2) + 1) - w * log(w) + (2 - w) * log(2 - w) - 2 * log(2)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), I(0))


def derivatives(x, storage, state, drive, remainder):
    """First-order system including the leading exterior tail. Time is a settled one-way flight."""
    a, y, v, integral = state[:4]
    b = a + x * y
    mu = x * (1 - x / 2)
    tail = mu * integral + remainder
    source = x * (drive - 2 * (a + y)) + x * b - tail - x * v
    p = state[4] if storage else source / 2
    acceleration = (x / mu) * (-p - x * v + x * b - tail - 2 * a - y + drive)
    return [p, v, acceleration, b, *([(source - 2 * p) / storage] if storage else [])]


def matrices(x, storage):
    size = 5 if storage else 4
    zero = [I(0)] * size
    cols = []
    for j in range(size):
        unit = zero.copy()
        unit[j] = I(1)
        cols.append(derivatives(x, storage, unit, 0, 0))
    return (
        list(zip(*cols, strict=True)),
        derivatives(x, storage, zero, 1, 0),
        derivatives(x, storage, zero, 0, 1),
    )


def poly(coeff, t):
    result = I(0)
    for c in reversed(coeff):
        result = result * t + c
    return result


def bernstein_range(coeff):
    n = len(coeff) - 1
    control = [
        sum((c * F(comb(j, k), comb(n, k)) for k, c in enumerate(coeff[: j + 1])), I(0))
        for j in range(n + 1)
    ]
    return I(min(c.low for c in control), max(c.high for c in control))


@cache
def vacuum_free_run(storage, later, steps):
    """Enclose the comparison ODE with the first exterior memory term included."""
    if storage not in (0, 1) or type(steps) is not int or steps < 2 or steps % 2:
        raise ValueError(
            "Use zero or unit storage and a positive even grid with at least two bins"
        )
    x = load()
    length = WIDTH if later else 2 * WIDTH
    h = length / steps
    A, c, d = matrices(x, storage)
    norm = max(sum(map(magnitude, row)) for row in A)
    n = len(A)
    end = [I(0)] * n
    pieces = []
    optical = I(0)
    integrals = [I(0), I(0)]
    b_max = F(0)
    for j in range(steps):
        start = j * h
        drive = [F(0)] * 5
        if start < WIDTH:
            for k in range(5):
                drive[k] = sum(
                    F(v) * comb(m, k) * (start / WIDTH) ** (m - k) * (h / WIDTH) ** k
                    for m, v in ((2, 30), (3, -60), (4, 30))
                    if m >= k
                )
        terms = [end]
        for k in range(DEGREE):
            force = drive[k] if k < 5 else 0
            terms.append(
                [
                    (dot(row, terms[-1]) + ci * force) * h / (k + 1)
                    for row, ci in zip(A, c, strict=True)
                ]
            )
        # After the quartic forcing ends, all subsequent terms are homogeneous.
        last = max(map(magnitude, terms[-1]))
        r = norm * h / (DEGREE + 1)
        if r >= 1:
            raise ValueError("Increase the number of bins for the Taylor enclosure")
        err = last * r / (1 - r)
        coeff = list(zip(*terms, strict=True))
        end = [plus_error(sum(z, I(0)), err) for z in coeff]
        b_terms = [a + x * y for a, y in zip(coeff[0], coeff[1], strict=True)]
        b_max = max(b_max, magnitude(bernstein_range(b_terms)) + (1 + x.high) * err)
        for k in range(2):
            integral = sum((v / (i + 1) for i, v in enumerate(coeff[k])), I(0))
            integrals[k] += h * plus_error(integral, err)
        p_coeff = [(k + 1) * v / h for k, v in enumerate(coeff[0][1:])]
        # Derivative tail is A times the omitted state beginning at order DEGREE.
        p_error = norm * (last + err)
        p = bernstein_range(p_coeff)
        weight = kernel_integral(length - start) - kernel_integral(length - start - h)
        mean = sum((co / (i + 1) for i, co in enumerate(p_coeff)), I(0))
        w = length - start
        minimum = I(*log_bounds(4 / (w * (2 - w)), PRECISION)) - 1
        covariance = (p.high - p.low) * (weight - h * minimum).high
        optical += plus_error(mean * weight, covariance + p_error * weight.high)
        pieces.append((b_terms, coeff[3], err))
    # I(t)=(2x-x²)/2 times int b plus a remainder. Bound the exact exterior.
    vmax = 2 * x.high
    lip = 6 * x.high + 12 * x.high**2 + 4 * x.high**3
    d0 = vmax * length**2 / 4
    eta = lip * length**2 / 8 + vmax**2 * length**3 / (8 * (1 - d0))
    amp = length * exp(I(norm * length)).high * max(map(magnitude, d))
    loop = (1 + x.high) * amp * eta
    if loop >= 1:
        raise ArithmeticError("The exterior feedback bound is inconclusive")
    b_true = b_max / (1 - loop)
    tail_error = eta * b_true
    state_error = amp * tail_error
    p_error = (
        state_error
        if storage
        else sum(map(magnitude, A[0])) * state_error + magnitude(d[0]) * tail_error
    )
    end = [plus_error(v, state_error) for v in end]
    return {
        "x": x,
        "length": length,
        "h": h,
        "parts": pieces,
        "end": end,
        "b_bound": b_true,
        "tail_error": tail_error,
        "state_error": state_error,
        "optical": plus_error(optical, p_error * kernel_integral(length).high),
        "integrals": [plus_error(z, state_error * length) for z in integrals],
    }


def past_boundary(run, t):
    """Boundary value b and its time integral at an enclosed retarded time."""
    if t.high <= 0:
        return I(0), I(0)
    h = run["h"]
    vals = []
    for j in range(max(0, t.low // h), min(len(run["parts"]), t.high // h + 1)):
        lo = max(0, t.low / h - j)
        hi = min(1, t.high / h - j)
        if lo > hi:
            continue
        b, B, err = run["parts"][j]
        s = I(lo, hi)
        vals.append(
            (
                plus_error(
                    poly(b, s), (1 + run["x"].high) * (err + run["state_error"])
                ),
                plus_error(poly(B, s), err + run["state_error"]),
            )
        )
    if t.low <= 0:
        vals.append((I(0), I(0)))
    return tuple(
        I(min(v.low for v in col), max(v.high for v in col))
        for col in zip(*vals, strict=True)
    )


def vacuum_cut(run, r):
    """Outward stress impulse and Cartesian field momentum in the northern half-annulus."""
    x, t = run["x"], run["length"]
    v = exp(2 * x * (1 - 1 / r))
    xi = I(((r - 1) / v).low, r - 1)
    ret = t - xi
    b, B = past_boundary(run, ret)
    a, y, _, Bwall = run["end"][:4]
    b_wall = a + x * y
    vmax = 2 * x.high
    d0 = vmax * t * t / 4
    hmax = run["b_bound"] / (1 - d0)
    cut_h = plus_error(b, d0 * hmax) if ret.high > 0 else I(0)
    cut_J = plus_error(B, d0 * t * hmax) if ret.high > 0 else I(0)
    L = 1 / (r * v.sqrt())
    cut = I(0)
    if ret.high > 0:
        jterm = plus_error(I(0), vmax * max(0, ret.high) * t * hmax / 2)
        cut = x * L * (cut_h + jterm + (v / r - v * x / r**2) * cut_J)
    # Integrate h_t=-h_xi+2h_q. L decreases from one to L(r).
    far = min(r, 1 + t * exp(2 * x).high)
    Lmin = 1 / (far * exp(x * (1 - 1 / far)))
    storage_error = (1 - Lmin.low + min(xi.high, t) * vmax * t / 2) * hmax
    pf = x * plus_error(b_wall - L * cut_h, storage_error)
    # Independent momentum balance, using the equatorial traction of field and matter.
    Aint, Yint = run["integrals"]
    material = x * (WIDTH - Aint - Yint)
    wedge_error = (1 - 1 / far) * exp(x * (1 - 1 / far)).high * t * hmax
    equator = (
        2 * x * (v.sqrt() * cut_J / r**2 - Bwall + I(-wedge_error, wedge_error))
        + x * x * Yint
    )
    return {
        "cut_impulse": cut,
        "field_momentum_interval": pf,
        "balanced_to_cut": material + equator - cut,
        "equator_material_impulse": material,
        "equator_field_impulse": equator,
    }


@cache
def solve(storage, later=False, cut=CUT, steps=96):
    r = rational(cut)
    if r <= 1:
        raise ValueError("Place the fixed test cut outside the equilibrium shell")
    run = vacuum_free_run(storage, later, steps)
    x = run["x"]
    a, y, v = run["end"][:3]
    relative = y + run["optical"]
    return {
        "echo": relative * shell.equal_echo(None),
        "relative_to_settled_clock": relative,
        "mirror_motion": y,
        "optical_and_clock": run["optical"],
        "wall_log_rate": a,
        "local_strain": y + a,
        "body_momentum": x * (1 - x / 2) * v,
        "state_error": I(run["state_error"]),
        **vacuum_cut(run, r),
    }
