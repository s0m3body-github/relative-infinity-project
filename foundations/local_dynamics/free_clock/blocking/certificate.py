"""Finite enclosures of the smooth clock and the error on further flat subdivisions."""

from fractions import Fraction as Q
from functools import lru_cache
from math import ceil
from .interval import I, SCALE, PI, angle, box, point, panels

LAMBDA = box("0.125", "0.135")
# Maximum absolute endpoint velocity and a closed nondegenerate shape chart.
TUBES = {0: ("2.85", "3.03", "1.395"), Q(1, 25): ("3.08", "3.27", "1.51")}

BANDS = (
    ("2.859", "3.027", "1.396"),
    ("2.89", "3.038", "1.407"),
    ("2.923", "3.05", "1.42"),
    ("2.96", "3.061", "1.433"),
    ("3.001", "3.077", "1.448"),
    ("3.048", "3.126", "1.464"),
    ("3.068", "3.182", "1.482"),
    ("3.081", "3.245", "1.503"),
)


def chart_for(mu):
    mu = point(mu)
    for m, chart in TUBES.items():
        v = point(m)
        if v.lo == mu.lo and v.hi == mu.hi:
            return (*chart, m, m)
    for i, chart in enumerate(BANDS):
        left, right = Q(i, 200), Q(i + 1, 200)
        if mu.lo >= point(left).lo and mu.hi <= point(right).hi:
            return (*chart, left, right)
    raise ValueError("Split the mass interval at the chart boundaries")


def coefficients(s, lam, order=1):
    r = (3 * s - 8).sqrt()
    j = angle(s) / s.sqrt()
    h = j - lam / r
    k = 12 / ((s - 2) * r)
    jp = (k - j) / (2 * s)
    hp = jp + 3 * lam / (2 * r * r.square())
    if order == 1:
        return h, k, hp
    inv1 = 1 / (s - 2)
    inv2 = 1 / (3 * s - 8)
    t = inv1 + 3 * inv2 / 2
    kp = -k * t
    kpp = k * (t.square() + inv1.square() + 9 * inv2.square() / 2)
    jpp = (kp - 3 * jp) / (2 * s)
    hpp = jpp - 27 * lam * inv2.square() / (4 * r)
    jppp = (kpp - 5 * jpp) / (2 * s)
    hppp = jppp + 405 * lam * inv2.square() * inv2 / (8 * r)
    return h, k, hp, kp, hpp, kpp, hppp


def equation(s, z, lam, mu):
    r = (3 * s - 8).sqrt()
    j = angle(s) / s.sqrt()
    # Grouping the Lambda term reduces cancellation near the outer boundary.
    return 2 * (s - z) * j + 2 * lam * (z / r - r / 3) - 8 * PI * mu


def regularity(mu):
    return checked_chart(chart_for(mu))


@lru_cache(maxsize=10)
def checked_chart(chart):
    low, high, vel, mu_low, mu_high = chart
    vmax = Q(vel)
    zlo = Q(-1, 500)
    zhi = vmax**2 + Q(1, 500)
    # The residual is affine in z and lambda separately at fixed s.
    for z in (zlo, zhi):
        for lam in (point("0.125"), point("0.135")):
            assert equation(point(low), point(z), lam, mu_low).hi < 0
            assert equation(point(high), point(z), lam, mu_high).lo > 0
    data = {}

    def collect(name, v):
        bounds = data.get(name)
        data[name] = I(min(v.lo, bounds.lo), max(v.hi, bounds.hi)) if bounds else v

    for s in panels(low, high, 48):
        h, k, hp, kp, hpp, _, _ = coefficients(s, LAMBDA, 2)
        for z in panels(zlo, zhi, 12):
            D = k + h - 2 * z * hp
            J = D - 2 * h
            Ds = kp + hp - 2 * z * hpp
            for key, v in [
                ("H", h),
                ("Hp", hp),
                ("D", D),
                ("J", J),
                ("Ds", Ds),
                ("Js", Ds - 2 * hp),
            ]:
                collect(key, v)
    assert data["D"].lo > 0 and data["J"].lo > 0
    return data


def root_enclosure(z, lam, mu, boundary=False):
    low, high, velocity, *_ = chart_for(mu)
    bounds = regularity(mu)
    if boundary:
        high = min(Q(high), 1 + Q(velocity) ** 2)
        for endpoint, sgn in ((low, -1), (high, 1)):
            for coeff in (point("0.125"), point("0.135")):
                t = point(endpoint)
                assert (sgn * equation(t, t - 1, coeff, mu)).lo > 0
    interval = box(low, high)
    for _ in range(16):
        mid = (interval.lo + interval.hi) // 2
        s = I(mid, mid)
        h, k, hp = coefficients(interval, lam)
        free_z = interval - 1 if boundary else z
        denom = k + h - 2 * free_z * hp
        name = "D"
        if boundary:
            denom -= 2 * h
            name = "J"
        denom = I(max(denom.lo, bounds[name].lo), min(denom.hi, bounds[name].hi))
        residual = equation(s, s - 1 if boundary else z, lam, mu)
        step = s - residual / denom
        narrowed = I(max(interval.lo, step.lo), min(interval.hi, step.hi))
        if interval.hi - interval.lo - (narrowed.hi - narrowed.lo) <= 3:
            return narrowed
        interval = narrowed
    return interval


def lambda_derivatives(s, z, lam):
    """S', partial_lambda S and partial_lambda S' at fixed z."""
    h, k, hp, kp, hpp, _, _ = coefficients(s, lam, 2)
    D = k + h - 2 * z * hp
    Ds = hp + kp - 2 * z * hpp
    p = 2 * h / D
    r = (3 * s - 8).sqrt()
    slam = (2 * r / 3 - 2 * z / r) / D
    plam = (
        2 * (hp * slam - 1 / r) - p * (Ds * slam - 1 / r - 3 * z / (r * r.square()))
    ) / D
    return p, slam, plam


def integrand_second(s, z, lam):
    """Second speed derivative of 1-S'(v²) for the midpoint remainder."""
    h, k, hp, kp, hpp, kpp, hppp = coefficients(s, lam, 2)
    D = k + h - 2 * z * hp
    Ds = hp + kp - 2 * z * hpp
    p = 2 * h / D
    q = (4 * hp * p - Ds * p.square()) / D
    Dss = hpp + kpp - 2 * z * hppp
    third = (
        6 * hp * q + 6 * hpp * p.square() - 3 * Ds * p * q - Dss * p.square() * p
    ) / D
    return -2 * q - 4 * z * third


def mass_derivatives(s, z, lam):
    # Derivatives in t=25 mu at fixed z, with dz/d(v²)=1.
    h, k, hp, kp, hpp, kpp, hppp = coefficients(s, lam, 2)
    D = k + h - 2 * z * hp
    Ds = hp + kp - 2 * z * hpp
    Dss = hpp + kpp - 2 * z * hppp
    p = 2 * h / D
    M = (8 * PI / 25) / D
    dtD = Ds * p - 2 * hp
    pt = -M * dtD / D
    M2 = -Ds * M.square() / D
    ptt = (-(Dss * p - 2 * hpp) * M.square() - 2 * Ds * M * pt - M2 * dtD) / D
    return M, M2, ptt


def clock(lam, mu, count, mass_curvature=False):
    # Solve s-1 = v_b² at the rim and normalize the integration interval to [0,1].
    sb = root_enclosure(None, lam, mu, boundary=True)
    vb = (sb - 1).sqrt()
    assert vb.hi <= point(chart_for(mu)[2]).hi and vb.lo > SCALE
    total = point(0)
    curvature = point(0)
    for i, t in enumerate(panels(0, 1, count)):
        v = vb * t
        z = v.square()
        mid = vb * point(Q(2 * i + 1, 2 * count))
        sm = root_enclosure(mid.square(), lam, mu)
        hm, km, hpm = coefficients(sm, lam)
        fm = 1 - 2 * hm / (km + hm - 2 * mid.square() * hpm)
        s = root_enclosure(z, lam, mu)
        second = integrand_second(s, z, lam)
        error = point(second.absmax()) * vb.square() / (24 * count**2)
        total += fm + I(-error.hi, error.hi)
        if mass_curvature:
            curvature += mass_derivatives(s, z, lam)[2]
    ans = 2 * vb * total / count
    if mass_curvature:
        M, M2, _ = mass_derivatives(sb, sb - 1, lam)
        p, _, _ = lambda_derivatives(sb, sb - 1, lam)
        return (
            ans,
            M2 / vb
            - M.square() / (2 * vb * vb.square() * (1 - p))
            - 2 * vb * curvature / count,
        )
    return ans


def lambda_slope(lam, mu, count):
    """Bound the change in the curved reading at fixed mass over a parameter box."""
    sb = root_enclosure(None, lam, mu, boundary=True)
    vb = (sb - 1).sqrt()
    assert vb.hi <= point(chart_for(mu)[2]).hi and vb.lo > SCALE
    _, sl, _ = lambda_derivatives(sb, sb - 1, lam)
    integrals = point(0)
    for t in panels(0, 1, count):
        z = (vb * t).square()
        s = root_enclosure(z, lam, mu)
        integrals += lambda_derivatives(s, z, lam)[2]
    return sl / vb - 2 * vb * integrals / count


def finite_bound(mu):
    b = regularity(mu)
    v = Q(chart_for(mu)[2])
    h0 = b["H"].absmax()
    h1 = b["Hp"].absmax()
    d = Q(b["D"].lo, SCALE)
    j = Q(b["J"].lo, SCALE)
    jm = b["J"].absmax()
    p = 2 * h0 / d
    q = h0 / j
    assert p < 1 and 2 * q < 1
    # Uniform shifts in reciprocal D and in the endpoint integrand H/D.
    recip = 2 * v * (b["Ds"].absmax() * p + 2 * h1) / d**2
    gprime = 2 * v * h1 * p / d + h0 * recip
    shape = p * v + 4 * (1 + p) * v * q
    cut = b["Js"].absmax() * shape / d + 2 * q * jm * recip
    bulk = gprime + 2 * q * cut + 2 * h1 * p * v / d + 2 * q * h0 * recip
    ends = 2 * h0 / d + 2 * (1 + p) * p * v / (1 - p)
    duration = 2 * v / (1 - 2 * q)
    return ceil(ends + bulk * duration)
