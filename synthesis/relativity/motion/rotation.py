"""First order in stationary rotation. Geometric units unless labelled."""

from dataclasses import dataclass
from math import cos, sin, sqrt, pi, isfinite, fsum
from itertools import product
import sys
from gravity.compact_binary.strong_fall.moving_shell.stress import records, exchange
from foundations.local_dynamics.contact_clock.recoil import records as recoil


@dataclass
class Solution:
    lapse: list
    mass: list
    pressure: list
    inertia: list
    shift: list
    flux: list
    balance: float


LAWS = ("stress", "bare", "unloaded")
SHAPES = ("uniform", "smooth", "peaked", "sine")
RADII = tuple(range(100, 141, 5))
SIZES = (64, 512, 4096, 32768)
TILTS = (0.9, 1.9, 2.9)
C = 299792458
G = 6.67430e-11
SHEAR = float(exchange.quadrupole_coefficient())
MEASURED = -1.247752
ERROR = 0.000079


def solve(radius, enclosed, rate, law="stress"):
    """Match nested vacua, then solve the symmetric angular problem in two sweeps."""
    n = len(radius)
    if not n or n != len(enclosed) or n != len(rate) or law not in LAWS:
        raise ValueError("one mass and one angular velocity per radius")
    lapse, mu, pressure, inertia, link = ([0.0] * n for _ in range(5))
    outer = 1.0
    inv = 0.0
    for i in reversed(range(n)):
        r = radius[i]
        m = enclosed[i]
        inside = enclosed[i - 1] if i else 0.0
        if not (
            isfinite(r)
            and isfinite(rate[i])
            and r > (radius[i - 1] if i else 0)
            and 0 <= inside <= m < r / 2
        ):
            raise ValueError(
                "increasing radii, nonnegative layers and positive exterior lapses required"
            )
        left = sqrt(1 - 2 * inside / r)
        right = sqrt(1 - 2 * m / r)
        lapse[i] = outer * right
        mu[i] = 2 * (m - inside) / (left + right)
        # 1 - s_in*s_out in a form that also resolves weak fields
        deficit = (2 * inside / r + 2 * m / r * left**2) / (1 + left * right)
        pressure[i] = mu[i] * deficit / (4 * left * right)
        load = mu[i] + (pressure[i] if law != "bare" else 0.0)
        inertia[i] = (2 / 3) * r * r * load / (lapse[i] if law != "unloaded" else 1.0)
        link[i] = 2 * outer * (r**-3 - inv)
        inv = r**-3
        outer = lapse[i] / left
    # Incoming flux as offset minus slope times the outer boundary shift.
    slope, offset = 0.0, 0.0
    affine = []
    for length, weight, spin in zip(link, inertia, rate):
        den = 1.0 + length * (weight + slope)
        slope = (slope + weight) / den
        offset = (offset + weight * spin) / den
        affine.append((offset, slope))
    shift, flux = [0.0] * n, [0.0] * n
    w = 0.0
    for i in reversed(range(n)):
        b, y = affine[i]
        flux[i] = b - y * w
        w += link[i] * flux[i]
        shift[i] = w
    source = fsum(t * v * (v - w) for t, v, w in zip(inertia, rate, shift))
    work = fsum(t * (v - w) ** 2 for t, v, w in zip(inertia, rate, shift)) + fsum(
        l * j * j for l, j in zip(link, flux)
    )
    return Solution(
        lapse,
        mu,
        pressure,
        inertia,
        shift,
        flux,
        abs(work - source) / max(work, 1e-300),
    )


def continuum(c, law):
    if not (0 < c < 0.5) or law not in ("stress", "bare"):
        raise ValueError("analytic linear-profile limit requires local time")
    q = c / (1 - 2 * c)
    a = 4 * q * (1 + q / 2 if law == "stress" else 1)
    n = 2 * a / (sqrt((3 - q) ** 2 + 4 * a) + 3 - q)
    return n / (n + 3)


def fraction(x, shape):
    if x == 1:
        return 1.0
    if shape == "uniform":
        return x**3
    if shape == "smooth":
        return x**3 * (5 - 3 * x**2) / 2
    if shape == "peaked":
        return x**3 * (35 - 42 * x**2 + 15 * x**4) / 8
    if shape == "sine":
        return sin(pi * x) / pi - x * cos(pi * x)
    if shape == "linear":
        return x
    raise ValueError(shape)


def profile(c, shape, law, n):
    r = [k / n for k in range(1, n + 1)]
    # Assign every mass element to its nearest shell. Keep m=C*r exactly
    # at each interface for the singular analytical control.
    edges = r if shape == "linear" else [min(1.0, x + 0.5 / n) for x in r]
    s = solve(r, [c * fraction(x, shape) for x in edges], [1.0] * n, law)
    return dict(
        inertia=s.flux[-1] / c,
        surface=s.shift[-1],
        centre=s.shift[0],
        max_pressure=max(p / u for p, u in zip(s.pressure, s.mass) if u > 0),
        min_lapse=s.lapse[0],
        balance=s.balance,
    )


def earth():
    joint = []
    rows = {}
    if recoil.current_strength("relative") != 4:
        raise ValueError("changed weak calibration")
    for report in [recoil.gyro_report(), recoil.node_report()]:
        (point,) = report["comparison"]["points"]
        pred = point["hajduch"]
        obs = point["observed"]
        tol = 1.96 * point["observed_se"] + report.get("systematic_budget_mas", 0)
        window = sorted([(obs - tol) / pred, (obs + tol) / pred])
        joint.append(window)
        rows[report["case"]] = dict(
            point,
            window=window,
            tolerance=tol,
            zero_residual=-obs,
            source=report["source"],
            unit=report["comparison"]["unit"],
        )
    return dict(
        common=[max(l for l, h in joint), min(h for l, h in joint)], records=rows
    )


def orbit(a, b, days, e, tilt):
    a, b, days, e, tilt = map(float, (a, b, days, e, tilt))
    rate = 2 * pi / (days * 86400)
    axis = (a + b) / cos(tilt * pi / 180)
    total = rate**2 * axis**3
    mass = total * b / (a + b)
    enhancement = (1 + 73 / 24 * e**2 + 37 / 96 * e**4) / (1 - e**2) ** 3.5
    quad = (
        -192
        * pi
        * SHEAR
        * rate**5
        * a
        * b
        * axis**5
        / (a + b) ** 2
        * enhancement
        * 1e12
    )
    return dict(mass_seconds=mass, quadrupole=quad)


def compare(radius_km, shape, law, size, tilt):
    a, b0, period, e, _ = map(float, records.AXES)
    width = 2 * float(records.AXIS_SD[1])
    radius = radius_km * 1000

    def calculate(b):
        o = orbit(a, b, period, e, tilt)
        c = o["mass_seconds"] * C / radius
        s = profile(c, shape, law, size)
        i38 = s["inertia"] * o["mass_seconds"] * C**3 / G * radius**2 / 1e38
        return dict(s, **o, inertia_38=i38, compactness=c, spin=i38 * 2.3e-5)

    z = calculate(b0)

    # Exact profile evaluations during each inversion. Never extrapolate beyond B's range.
    def band(fn):
        left, right = b0 - width, b0 + width
        upper, lower = fn(left), fn(right)
        center = fn(b0)
        if not lower < center < upper:
            raise ArithmeticError("check monotonicity")

        def root(target):
            if target >= upper:
                return left
            if target <= lower:
                return right
            l, h = left, right
            for _ in range(25):
                mid = (l + h) / 2
                if fn(mid) > target:
                    l = mid
                else:
                    h = mid
            return (l + h) / 2

        interval = None
        if lower <= MEASURED + 2 * ERROR and upper >= MEASURED - 2 * ERROR:
            interval = [root(MEASURED + 2 * ERROR), root(MEASURED - 2 * ERROR)]
        return dict(
            prediction=center,
            residual=center - MEASURED,
            central_pass=abs(center - MEASURED) <= 2 * ERROR,
            with_higher_order_residual=center - 1.75e-5 - MEASURED,
            endpoint_values=[lower, upper],
            b=interval,
        )

    def candidate(b):
        val = calculate(b)
        return val["quadrupole"] + val["spin"]

    cand = band(candidate)
    ref = band(lambda b: orbit(a, b, period, e, tilt)["quadrupole"] + 2.9e-5)
    overlap = None
    if cand["b"] and ref["b"]:
        l, h = max(cand["b"][0], ref["b"][0]), min(cand["b"][1], ref["b"][1])
        if l <= h:
            mid = (l + h) / 2
            val = calculate(mid)
            overlap = dict(
                interval=[l, h],
                witness=mid,
                spin=val["spin"],
                candidate_residual=val["quadrupole"] + val["spin"] - MEASURED,
                standard_residual=val["quadrupole"] + 2.9e-5 - MEASURED,
            )
    return dict(z, candidate=cand, standard=ref, overlap_b=overlap)


def packet(law, shape, radius, sizes=SIZES, progress=lambda i, j: None):
    grid = []
    for i, (tilt, n) in enumerate(product(TILTS, sizes)):
        case = compare(radius / 10, shape, law, n, tilt)
        if law != "unloaded":
            c = case["compactness"]
            case["analytic_error"] = profile(c, "linear", law, n)[
                "surface"
            ] - continuum(c, law)
        grid.append(dict(case, tilt=tilt, n=n))
        progress(i + 1, len(TILTS) * len(sizes))
    return dict(grid=grid, law=law, shape=shape, radius=radius)


def reduce(packets):
    expected = set(product(LAWS, SHAPES, RADII))
    rows = []
    for params, files in packets:
        data = files["rotation.json"]
        if any(data[k] != v for k, v in params.items()):
            raise ValueError("metadata")
        expected.remove((data["law"], data["shape"], data["radius"]))
        grid = data["grid"]
        if [(e["tilt"], e["n"]) for e in grid] != list(product(TILTS, SIZES)):
            raise ValueError("incomplete")
        for z, old in zip(grid[1:], grid):
            if z["n"] != SIZES[-1]:
                continue
            rows.append(
                dict(z, **params, refinement=z["inertia_38"] - old["inertia_38"])
            )
    if expected:
        raise ValueError("missing spin grids")

    def span(values):
        v = list(values)
        return [min(v), max(v)]

    summaries = {}
    for law, tilt in product(LAWS, TILTS):
        s = [x for x in rows if x["law"] == law and x["tilt"] == tilt]
        common = [x["overlap_b"]["interval"] for x in s if x["overlap_b"]]
        summaries[f"{law}/{tilt}"] = dict(
            count=len(s),
            shared=len(common),
            central_pass=sum(x["candidate"]["central_pass"] for x in s),
            max_balance=max(x["balance"] for x in s),
            max_pressure=max(x["max_pressure"] for x in s),
            inertia_38=span(x["inertia_38"] for x in s),
            spin=span(x["spin"] for x in s),
            residual=span(x["candidate"]["residual"] for x in s),
            refinement=span(x["refinement"] for x in s),
            analytic_error=(
                span(x["analytic_error"] for x in s) if law != "unloaded" else None
            ),
            b_for_all=(
                [max(x[0] for x in common), min(x[1] for x in common)]
                if len(common) == len(s)
                else None
            ),
        )
    return dict(earth=earth(), summaries=summaries, rows=rows)


def main(action, *args):
    from rip_queue.parallel_reductions import parents
    from rip_queue.science import evidence, verdict
    from rip_queue.progress import report

    if action == "solve":
        law, shape, radius = args
        evidence(
            "rotation",
            packet(
                law, shape, int(radius), progress=lambda i, n: report(i, n, "profiles")
            ),
        )
    elif action == "score":
        packets, hashes = parents("motion-spin")
        evidence("rotation", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
