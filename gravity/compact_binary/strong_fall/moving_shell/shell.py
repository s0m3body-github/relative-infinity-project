"""A coasting spherical guide with fixed wave action, material tension and a matched exterior."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise
from math import ceil

from foundations.finite_math.two_body_echo.radial import log_bounds
from foundations.local_dynamics.contact_clock import law
from foundations.local_dynamics.contact_clock.recoil import pair
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

WAVE = F(1331, 360)
TENSION = F(79, 1000)


def lab_separation(rest, velocity):
    """Simultaneous separation of a pair of steadily coasting endpoints."""
    v = pair.velocity(velocity)
    r = pair.triple(rest)
    inverse_gamma = I(1 - pair.dot(v, v)).sqrt()
    projection = pair.dot(v, r) / (1 + inverse_gamma)
    return tuple(x - projection * t for x, t in zip(r, v, strict=True))


def retarded_tree(separations, velocity):
    """Evaluate the null-root Jacobian at each link and the single root proper-time factor."""
    v = pair.velocity(velocity)
    speed_factor = 1 - pair.dot(v, v)
    inverse_gamma = I(speed_factor).sqrt()
    value = inverse_gamma
    delays = []
    for d in separations:
        d2 = pair.dot(d, d)
        along = pair.dot(v, d)
        disc = along * along + speed_factor * d2
        root = (disc if isinstance(disc, I) else I(disc)).sqrt()
        delay = d2 / (root + along)
        jacobian = (speed_factor * delay + along) / inverse_gamma
        value = value * pair.weight(v, v) / jacobian
        delays.append(delay)
    return value, delays


def coasting_reading(work, speed):
    """Mass from two action rates and Noether momentum of the same translating state."""
    v = rational(speed)
    if not 0 < abs(v) < 1:
        raise ValueError("Use a nonzero timelike speed")
    w = work if isinstance(work, I) else I(work)
    gamma = I(1 / (1 - v * v)).sqrt()
    k = 1 / gamma
    moving = -w * k
    change_per_speed_squared = w / (1 + k)
    return {
        "action_per_empty_time": moving,
        "mass_from_action": change_per_speed_squared * (1 + k),
        "momentum": w * v * gamma,
        "energy": w * gamma,
    }


def tail_terms(charge, boundary):
    q, b = rational(charge), rational(boundary)
    if b <= 0:
        raise ValueError("The cut must enclose the body")
    return q * q / (2 * b), q * q / (6 * b)


def absolute_shell():
    r, u = F(5), F(1, 5)
    f, fp, fpp = law.derivatives(u, "transfer")
    field = r * u * u / 2
    wave = WAVE * f * f / r
    # Vary radius and load independently, holding the material parameters fixed.
    d_r = u * u / 2 + TENSION - wave / r
    d_u = r * u + 2 * WAVE * f * fp / r
    rr = 2 * wave / r**2
    uu = r + 2 * WAVE * (fp * fp + f * fpp) / r
    ru = u - 2 * WAVE * f * fp / r**2
    return {
        "radius": r,
        "rate": f,
        "charge": r * u,
        "work": field + wave + TENSION * r,
        "forces": (d_r, d_u),
        "hessian_determinant": rr * uu - ru * ru,
        "echo": I(r / f) / (I(WAVE / TENSION)).sqrt(),
    }


def link_work(inner, outer):
    """Unit conductance, forward and reverse count ratios with the equal-rate cost removed."""
    return (inner - outer) * (inner - outer) / (2 * inner * outer)


def series_contact(conductance, inner, outer):
    """Log-ratio work selected by exact series composition, with a bounded endpoint flux."""
    c, a, b = map(rational, (conductance, inner, outer))
    if min(c, a, b) <= 0:
        raise ValueError("A relaxed link needs positive conductance and clock rates")
    drop = I(*log_bounds(b / a, F(1, 10**24)))
    return {"flux": c * drop, "work": c * drop * drop / 2}


def series_echo(tension, tolerance):
    """One-terminal central clock on the stable branch, to arbitrary rational precision."""
    t, eps = map(rational, (tension, tolerance))
    if not 0 < t < F(1, 8) or eps <= 0:
        raise ValueError(
            "Use a stable positive tension below 1/8 and positive clock tolerance"
        )
    scale = ceil(4 / eps)
    lo, hi = root_bounds(1 - 8 * t, scale)
    return root_bounds((1 + lo) / 2, scale)[0], root_bounds((1 + hi) / 2, scale)[1]


def _weight(n):
    if n is None:
        return F(0)
    if type(n) is not int or n < 1:
        raise ValueError("Use a positive integer number of exterior contacts")
    return F(1, n * n)


def equal_load(n):
    """Weak stable solution at equal resistance fractions, including its refinement bound."""
    z = _weight(n)
    t = TENSION
    return 2 * (2 * t - t * t * z) / (1 - t * z + I(1 - 8 * t + 4 * t * t * z).sqrt())


def weak_mass_ratios(absolute_load, parts):
    """Solve both actions at the same gravitational strength, tension and wave occupation."""
    u = rational(absolute_load)
    inverse_n2 = _weight(parts)
    if not 0 < u < F(1, 4) or parts is None:
        raise ValueError(
            "Use a weak positive absolute load and a finite equal partition"
        )
    s = u - u * u - u**3 / 4
    charge = law.rate(u) * I(u / (s * (1 - u * u / 4))).sqrt()
    x = (
        2
        * (s - s * s * inverse_n2 / 4)
        / (1 - s * inverse_n2 / 2 + I(1 - 4 * s + s * s * inverse_n2).sqrt())
    )
    drop = x / parts
    factor = 1 / ((1 + drop * drop).sqrt() + drop)
    rate = I(1)
    for _ in range(parts):
        rate *= factor
    return {
        "bare_compactness": s,
        "absolute_charge": charge,
        "absolute_inertia": charge * (1 - u * u / 4),
        "ratio_charge_and_inertia": rate * (x / s).sqrt(),
    }


@cache
def equal_echo(n):
    return (2 * TENSION / equal_load(n)).sqrt()


def required_parts(tolerance):
    """Sharp size criterion. The echo approaches its lower bound monotonically as n grows."""
    eps = rational(tolerance)
    if eps <= 0:
        raise ValueError("Echo tolerance must be positive")

    def enough(n):
        k = TENSION / (2 * n * n)

        def polynomial(e):
            y = e * e
            return y * y - y + 2 * TENSION - k * (1 - y) ** 2

        # The limiting echo is the upper root of e^4-e^2+2T=0.
        # This comparison terminates also for tiny rational tolerances, as proved in the study.
        lo, hi = F(4, 5), F(1)
        while True:
            if polynomial(lo + eps) >= 0:
                return True
            if polynomial(hi + eps) <= 0:
                return False
            mid = (lo + hi) / 2
            y = mid * mid
            if y * y - y + 2 * TENSION < 0:
                lo = mid
            else:
                hi = mid

    lo, hi = 0, 1
    while not enough(hi):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    return hi


def _energy_density(x, parts):
    return sum(p * x * x / (1 + (1 + p * p * x * x).sqrt()) for p in parts)


def partition_shell(fractions):
    """Use one field and one material equilibrium for an arbitrary finite exterior partition."""
    parts = tuple(map(rational, fractions))
    if not parts or min(parts) <= 0 or sum(parts) != 1:
        raise ValueError("Positive resistance fractions must sum to one")
    lo, hi = F(0), equal_load(None).high
    min_slope = F(1, 2) - hi
    for _ in range(64):
        mid = (lo + hi) / 2
        residual = mid / 2 - _energy_density(I(mid), parts) - TENSION
        if residual.high < 0:
            lo = mid
        elif residual.low > 0:
            hi = mid
        else:
            lo = max(lo, mid - residual.high / min_slope)
            hi = min(hi, mid - residual.low / min_slope)
            break
    x = I(lo, hi)
    rate = I(1)
    energy = I(0)
    slope = I(F(1, 2))
    for p in parts:
        root = (1 + p * p * x * x).sqrt()
        ratio = 1 / (root + p * x)
        rate = rate * ratio
        energy += p * x * x / (1 + root)
        slope -= p * x / root
    per_radius = TENSION + energy
    r = rate * (WAVE / per_radius).sqrt()
    wave = WAVE * rate * rate / r
    field = energy * r
    q = r * x
    return {
        "rate": rate,
        "radius": r,
        "load": x,
        "charge": q,
        "work": field + wave + TENSION * r,
        "radial_residual": per_radius - wave / r,
        "source_residual": q - 2 * wave,
        "stable_slope": slope,
        "echo": (r / rate) / (I(WAVE / TENSION)).sqrt(),
    }


def shadow_band(max_step, mass_step):
    """Critical angular radius in units of the locally calibrated weak mass, minus GR, fractionally."""
    from ..records import shadow_excess

    h, k = map(rational, (max_step, mass_step))
    if not 0 < k <= h <= 1:
        raise ValueError(
            "Use a weak calibration step no larger than the maximum load step, at most one"
        )
    limit = shadow_excess(None) + 1
    return I((limit * (1 - h * h / 6)).low, (limit / (1 - k * k / 6)).high) - 1


def _radial_links(radii, rates, boundary):
    r = tuple(map(rational, radii))
    f = tuple(map(rational, rates))
    b = rational(boundary)
    if not r or len(f) != len(r) or min(r) <= 0 or min(f) <= 0 or b <= 0:
        raise ValueError("The material needs positive radii and clock rates")
    c = [law.shell(inner, outer) for inner, outer in pairwise(r)] + [r[-1]]
    links = list(zip(c, f, (*f[1:], b), strict=True))
    h = [link_work(i, j) for _, i, j in links]
    flux = [k * (j / i - i / j) / 2 for k, i, j in links]
    stress = [k * k * z for k, z in zip(c, h, strict=True)]
    return r, f, sum(k * z for k, z in zip(c, h, strict=True)), flux, stress


def layer_material(radii, rates):
    """Choose positive B and K for a stationary witness with E(V)=B+K/V."""
    r, f, _, flux, stress = _radial_links(radii, rates, 1)
    pressure_out = F(0)
    bare, stiff = [], []
    for i in reversed(range(len(r))):
        inside = r[i - 1] if i else 0
        source = flux[i] - (flux[i - 1] if i else 0)
        volume = (r[i] ** 3 - inside**3) / f[i] ** 3
        pressure_out += (stress[i] - (stress[i - 1] if i else 0)) / (3 * r[i] ** 4)
        pressure = pressure_out * f[i] ** 2
        bare.append(source / f[i] - 4 * pressure * volume)
        stiff.append(pressure * volume**2)
    if min(*bare, *stiff) <= 0:
        raise ValueError(
            "These profiles have no positive witness of the specified material"
        )
    return bare[::-1], stiff[::-1]


def layer_variations(radii, rates, boundary, bare, stiff):
    """Evaluate the original action and independent load and radius variations on a fixed material."""
    r, f, field, flux, stress = _radial_links(radii, rates, boundary)
    volumes = [
        (outer**3 - inner**3) / fi**3
        for outer, inner, fi in zip(r, (0, *r[:-1]), f, strict=True)
    ]
    energy = [b + k / v for b, k, v in zip(bare, stiff, volumes, strict=True)]
    p = [k / v**2 for k, v in zip(stiff, volumes, strict=True)]
    source = [
        fi * (e + 3 * pi * v)
        for fi, e, pi, v in zip(f, energy, p, volumes, strict=True)
    ]
    load = [
        q - inner - origin
        for q, inner, origin in zip(flux, (0, *flux[:-1]), source, strict=True)
    ]
    coord_p = [pi / fi**2 for pi, fi in zip(p, f, strict=True)]
    radius = [
        (d - prev) / ri**2 - 3 * ri**2 * (p1 - p2)
        for d, prev, ri, p1, p2 in zip(
            stress, (0, *stress[:-1]), r, coord_p, (*coord_p[1:], 0), strict=True
        )
    ]
    return {
        "outer_charge": flux[-1],
        "work": field + sum(fi * e for fi, e in zip(f, energy, strict=True)),
        "source": source,
        "load_variations": load,
        "radius_variations": radius,
    }


def equilibrium_response(radii, rates):
    """Evaluate boundary flux and stationary work independently for one fixed material."""
    bare, stiff = layer_material(radii, rates)
    home = layer_variations(radii, rates, 1, bare, stiff)
    b = F(9, 11)
    changed = layer_variations(
        [b * r for r in radii], [b * f for f in rates], b, bare, stiff
    )
    for state in (home, changed):
        if any(state["radius_variations"]) or any(state["load_variations"]):
            raise ArithmeticError("The material is not in force balance")
    return {
        "charge_from_boundary": home["outer_charge"],
        "charge_from_scale": (changed["work"] - home["work"]) / (b - 1),
        "inertia": home["work"],
    }


def mesh_shadow(steps):
    """Minimize the impact along one whole vacuum mesh with linear interpolation of log rate."""
    from foundations.finite_math.relative_infinity_exponential import exp_interval

    steps = tuple(map(rational, steps))
    if not steps or min(steps) <= 0 or max(steps) > 1 or sum(steps) < 1:
        raise ValueError(
            "The dark inner edge must reach x=1 with positive load increments of at most one"
        )
    width = F(1, 10**24)

    @cache
    def slope(h):
        if h < F(1, 65536):
            return I(1 - h * h / 6, 1 - h * h / 6 + 3 * h**4 / 40)
        s = (1 + I(h * h)).sqrt() + h
        return I(log_bounds(s.low, width)[0], log_bounds(s.high, width)[1]) / h

    def exp(z):
        return I(exp_interval(z.low, width)[1], exp_interval(z.high, width)[2])

    x = F(0)
    redshift = I(1)
    candidates = []
    for h in steps:
        if x + h >= F(1, 2) and x <= 1:
            m = slope(h)
            # Every slope is between 5/6 and one. The global minimum is on [1/2,1].
            z = 1 / (2 * m)
            at = I(min(x + h, max(x, z.low)), min(x + h, max(x, z.high)))
            impact = redshift * redshift * exp(2 * m * (at - x)) / at
            candidates.append(impact)
        if x + h >= 1:
            break
        redshift = redshift * ((1 + I(h * h)).sqrt() + h)
        x += h
    smallest = I(min(v.low for v in candidates), min(v.high for v in candidates))
    return smallest / (3 * I(3).sqrt() * slope(steps[0])) - 1
