"""One continuous orbit, the joint clock/shape measurement, and old adverse controls."""

from itertools import product
import sys
import numpy as np
from rip_queue.progress import report
from . import radial, figure
from ..double import orbit as o, study as stars, transfer
from ..double.transfer import extent

MODELS = radial.LAWS + ("first",)
NU_DOT = -3.4158071e-15
PADDING = 1.5


def orbit(inertia, law, angle, x, advance, n=o.N, e=o.E, current=1.0, transport=1.0):
    d = 1 - e * e
    s = np.cos(np.deg2rad(angle))
    k = advance / (o.YEAR_DEG * n)
    speed = np.sqrt(k * d / 3)
    b = n * x / (s * speed)
    for _ in range(8):
        a = 1 - b
        eta = a * b
        t = speed**3 / n
        corr = 1 + radial.mass_coefficient(a) * speed**2
        scale = radial.leading(eta, "relative")
        second = 0 * speed if law == "first" else radial.second(a, e, law) * speed**4
        angular = eta * t**2 * float(o.C**5) * np.sqrt(d) / (o.G * speed)
        precess_a = speed**2 * b * (2 * a * current + 1.5 * b * transport) / d
        drag = -2 * precess_a * 2 * np.pi * o.NU * inertia * 1e38 / angular
        speed = np.sqrt((k - second - drag) * d / scale)
        b = n * x * corr / (s * speed)
    qdot = (
        -192
        * np.pi
        * o.rotation.SHEAR
        * speed**5
        * eta
        * (1 + 73 * e**2 / 24 + 37 * e**4 / 96)
        / d**3.5
        * 1e12
    )
    # Subtract the same external Doppler drift in the orbital and spin reductions.
    period = 2 * np.pi / n
    intrinsic = NU_DOT + o.NU * (-1.68e-16) / period
    loss = (
        -2
        * period
        * (2 * np.pi) ** 2
        * o.NU
        * intrinsic
        * inertia
        * 1e38
        * o.G
        / (t * float(o.C**5))
        * 1e12
    )
    xp = speed * b * s / (corr * n)
    return dict(
        mass_a=t * a / o.SUN,
        mass_b=t * b / o.SUN,
        beta=speed,
        tilt=angle,
        x=xp,
        b=xp * a / b,
        zs=-np.log(2 * np.sin(np.deg2rad(angle) / 2) ** 2),
        advance=(scale * speed**2 / d + second + drag) * n * o.YEAR_DEG,
        drag=drag * n * o.YEAR_DEG,
        second=second * n * o.YEAR_DEG,
        range=t * b * 1e6,
        gamma=1e6 * e / n * speed**2 * b * (1 + b),
        theta=1e6 * radial.deformation(a) * speed**2,
        spin=n
        * o.YEAR_DEG
        * speed**2
        * a
        * (2 * b * current + 1.5 * a * transport)
        / d,
        loss=loss,
        quadrupole=qdot,
        decay=qdot + loss,
    )


def leading_box():
    # Bound leading advance from the axes alone. Keep the wide inclination envelope.
    xl, xh = o.bounds("x_h")[0], o.bounds("x")[1]
    bl, bh = o.bounds("b")
    al, ah = bl / (bl + xh), bh / (bh + xl)
    out = {}
    for law in ("relative", "instant", "linear", "external"):
        factors = [radial.leading(a * (1 - a), law) for a in (al, ah)]
        vals = []
        for j in (0, 1):
            sign = 2 * j - 1
            n = 2 * np.pi / ((o.DAYS - sign * 2e-12) * 86400)
            v = n * ((xl, xh)[j] + (bl, bh)[j]) / np.cos(np.deg2rad(o.ALL_GEOMETRY[j]))
            e = o.E + sign * 122e-9
            vals.append(
                float(sorted(factors)[j] * v * v / (1 - e * e) * n * o.YEAR_DEG)
            )
        out[law] = vals
    return out


def limits(theta, level=1, pad=0.0):
    # Clip each loop by the horizontal strip. Positive padding shrinks the
    # interval to points inside for the whole strip, negative enlarges it.
    values = np.asarray(theta)
    low = float(np.min(values)) - abs(pad) * 110 / 432
    high = float(np.max(values)) + abs(pad) * 110 / 432
    steps = sorted({low, high} | {y for x, y in figure.read()[level] if low < y < high})
    samples = np.array([figure.interval(y, level) for y in steps])
    if len(steps) == 1:
        return samples[0, 0], samples[0, 1]
    edges = [
        np.interp(values + z * pad * 110 / 432, steps, samples[:, j])
        for j in (0, 1)
        for z in (-1, 1)
    ]
    lo, hi = (np.maximum, np.minimum) if pad >= 0 else (np.minimum, np.maximum)
    L = lo(*edges[:2])
    H = hi(*edges[2:])
    for y, (l, h) in zip(steps[1:-1], samples[1:-1]):
        active = abs(values - y) <= abs(pad) * 110 / 432
        L = np.where(active, lo(L, l), L)
        H = np.where(active, hi(H, h), H)
    return L + pad / 480, H - pad / 480


def model(tab, name):
    angles, params = transfer.corners()
    errors = []

    def linked(angle):
        i = 1.28
        for _ in range(7):
            q = orbit(i, name, angle, **params)
            mass = q["mass_a"]
            if np.min(mass) < tab.domain[0] or np.max(mass) > tab.domain[1]:
                raise ValueError("outside mass table")
            new = tab(mass)
            err = float(np.max(abs(i - new)))
            if err < 1e-11:
                errors.append(err)
                q["i38"] = new
                return q
            i = new
        raise ArithmeticError("inertia did not converge")

    q = linked(angles)
    z = o.signed(q, np)
    clocks = {}
    for key, theta in [("predicted", q["theta"]), ("round", np.zeros_like(angles))]:
        for level in (0, 1):
            low, high = limits(theta, level, PADDING)
            clocks[key + str(level)] = np.minimum(q["gamma"] - low, high - q["gamma"])
    nomask = np.logical_and.reduce(
        [abs(z[k]) <= 2 + 1e-7 for k in o.MAIN if k != "gamma"]
    )
    core = nomask & (clocks["predicted1"] >= 0)
    old = nomask & (abs(z["gamma"]) <= 2)
    wave = np.logical_and.reduce(
        [abs(z[k]) <= 2 + 1e-7 for k in o.MAIN if k not in ("gamma", "decay")]
    )
    wave &= abs(z["decay"] - 0.0000175 / o.DATA["decay"][1]) <= 2

    # Remove the timing shapes while keeping all remaining measured targets.
    def excess(theta, pad):
        w = linked(theta)
        scores = o.signed(w, np)
        limits_low, limits_high = limits(w["theta"], 1, pad)
        return np.maximum.reduce(
            [abs(scores[k]) - 2 for k in o.TARGETS if k != "gamma"]
            + [(w["gamma"] - limits_high) / 0.094, (limits_low - w["gamma"]) / 0.094]
        )

    def edge(pad):
        low, high = [np.full_like(angles, t) for t in o.ALL_GEOMETRY]
        grid = excess(np.linspace(*o.ALL_GEOMETRY, 33)[:, None], pad)
        valid = grid[0] <= 0
        if not (
            np.all(grid[-1] > 0)
            and np.all(np.sum(np.diff(grid > 0, axis=0), axis=0) == valid.astype(int))
        ):
            raise ValueError("check for disconnected angle windows")
        if not valid.any():
            return None, len(low)
        for _ in range(34):
            mid = (low + high) * 0.5
            ok = excess(mid, pad) <= 0
            low, high = np.where(ok, mid, low), np.where(ok, high, mid)
        return extent(low[valid]), int(sum(~valid))

    edges = [edge(pad) for pad in (PADDING, 0.0, -PADDING)]
    mid = {k: float(v[-1]) for k, v in q.items()}
    return dict(
        count=len(angles),
        joint95=int(sum(core)),
        old=int(sum(old)),
        plus_wave=int(sum((clocks["predicted1"] >= 0) & wave)),
        tight=int(sum(core & (abs(z["spin_iterative"]) <= 2))),
        nominal=mid,
        nominal_z={k: float(v[-1]) for k, v in z.items()},
        z={k: extent(v) for k, v in z.items()},
        forecasts={k: extent(v) for k, v in q.items()},
        margins={k: extent(v) for k, v in clocks.items()},
        blind=edges[1][0],
        inside=edges[0][0],
        outside=edges[-1][0],
        empty=edges[1][1],
        error=max(errors),
    )


def packet(law, shape, radius, size=32768):
    rad = radius * 100.0
    mass = np.linspace(1.336, 1.339, 9)
    values = []
    for j, m in enumerate(mass):
        t = float(m) * o.SUN
        p = o.rotation.profile(t * o.C / rad, shape, law, size)
        values.append(p["inertia"] * t * o.C**3 / o.G * rad**2 / 1e38)
        report(j + 1, len(MODELS) + 9, "profiles and laws")
    tab = np.polynomial.Chebyshev.fit(mass[::2], values[::2], 4)
    check = float(max(abs(tab(mass[1::2]) - values[1::2])))
    if check > 2e-8:
        raise ArithmeticError("profile accuracy")
    results = {}
    for j, name in enumerate(MODELS):
        results[name] = model(tab, name)
        report(j + 10, len(MODELS) + 9, "profiles and laws")
    return dict(key=[law, shape, radius], size=size, models=results, table_error=check)


def reduce(packets):
    todo = set(stars.GRID)
    cells = {}
    for p, files in packets:
        r = files["timing.json"]
        key = (p["law"], p["shape"], p["radius"])
        if list(key) != r["key"] or key not in todo or r["size"] != 32768:
            raise ValueError("wrong star")
        todo.remove(key)
        cells[key] = r
    if todo:
        raise ValueError("missing structure choices")
    summary = {}
    for law in MODELS:
        rows = [cells[k]["models"][law] for k in stars.GRID]
        summary[law] = dict(
            counts={
                k: sum(r[k] for r in rows)
                for k in ("count", "joint95", "old", "plus_wave", "tight", "empty")
            },
            angles={
                k: extent([r[k] for r in rows if r[k] is not None])
                for k in ("inside", "blind", "outside")
            },
            ranges={
                k: {v: extent([r[k][v] for r in rows]) for v in rows[0][k]}
                for k in ("z", "forecasts", "margins")
            },
            peak_error=max(r["error"] for r in rows),
        )
    return dict(
        summary=summary,
        example=cells["stress", "smooth", 120],
        leading=leading_box(),
        table_error=max(r["table_error"] for r in cells.values()),
    )


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("timing", packet(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-timing")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
