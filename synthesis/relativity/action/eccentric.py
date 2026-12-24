"""J1757−1854. Independent polarization choices, one common orbit per reading."""

from itertools import product
import sys
import numpy as np
from gravity.compact_binary.strong_fall.moving_shell.stress.delay import records
from ..double import orbit as o, study as stars
from ..double.transfer import extent
from . import radial, singha, timing
from rip_queue.progress import report

# Cameron et al. (2023), Table 3. Sense, misalignment, reference phase and errors.
ANGLES = {
    1: (1, 132, 4, 8, 3),
    2: (1, 46, 4, 168, 3),
    3: (-1, 128, 4, 9, 3),
    4: (-1, 52, 4, 168, 2),
}
EPOCHS = {
    "start": 57405,
    "reference": 58499.132033148,
    "middle": 59081,
    "timing": 60000.104420185,
    "end": 60757,
}
NU = 46.5176158883935
NUDOT = -5.68353e-15
STEPS = 129
MODELS = timing.MODELS


def grid(solution, steps):
    sign, delta, ed, phase, ep = ANGLES[solution]
    corners = list(product((-2, 2), repeat=4)) + [(0,) * 4]
    spin = list(product((-2, 0, 2), repeat=2))
    spin.remove((0, 0))
    spin.append((0, 0))
    # Keep one full scan with central timing and spin geometry as the final rows.
    a, b, k, x, ds, ps, z = np.array(
        [(*r, *s, j) for r, s, j in product(corners, spin, np.linspace(-2, 2, steps))]
        + [(0,) * 7],
        float,
    ).T
    P, e, advance, _ = records.orbit("j1757")
    return dict(
        period=86400 * (P[0] + a * P[1]),
        ecc=e[0] + b * e[1],
        advance=advance[0] + k * advance[1],
        x=2.2378066 + x * 9e-7,
        zeta=0.911 + 0.006 * z,
        sign=sign,
        delta=np.radians(delta + ds * ed),
        phase=np.radians(phase + ps * ep),
    )


def solve(p, law, tab, epoch="middle"):
    nu, nudot = p.get("spin_calibration", (NU, NUDOT))
    z = p["zeta"]
    si = 2 * z / (1 + z * z)
    ci = p["sign"] * (1 - z * z) / (1 + z * z)
    cd, sd = np.cos(p["delta"]), np.sin(p["delta"])
    period = p["period"]
    n = 2 * np.pi / period
    k = p["advance"] / (n * o.YEAR_DEG)
    D = 1 - p["ecc"] ** 2
    beta = np.sqrt(k * D / 3)
    b = n * p["x"] / (si * beta)
    for it in range(8):
        a = 1 - b
        eta = a * b
        t = beta**3 / n
        omega = n * beta**2 * b * (4 * a + 3 * b) / (2 * D)
        phi = p["phase"] + omega * 86400 * (EPOCHS[epoch] - EPOCHS["reference"])
        cl = cd * ci - sd * si * np.cos(phi)
        ratio = (cl * ci - cd) / (si * (1 - cl**2))
        # DD 1986 §3.2 and Singha et al. equations 3–5.
        eps = -ratio / (nu * period * np.sqrt(D) * si)
        e = p["ecc"] / (1 + eps)
        x = p["x"] / (1 + eps)
        D = 1 - e * e
        corr = 1 + radial.mass_coefficient(a) * beta**2
        second = 0 * beta if law == "first" else radial.second(a, e, law) * beta**4
        m = a * t / o.SUN
        i = tab(m)
        spin = 2 * np.pi * nu * i * 1e38
        L = eta * t**2 * float(o.C**5) * np.sqrt(D) / (o.G * beta)
        drag = (omega / n) * (spin / L) * ((1 - 3 * si**2) * cd - ci * cl) / si**2
        beta = np.sqrt((k - second - drag) * D / 3)
        b = n * x * corr / (si * beta)
    theta = radial.deformation(a) * beta**2 * 1e6
    quad = (
        -192
        * np.pi
        * o.rotation.SHEAR
        * beta**5
        * eta
        * (1 + 73 * e**2 / 24 + 37 * e**4 / 96)
        / D**3.5
        * 1e15
    )
    loss = (
        -2
        * period
        * (2 * np.pi) ** 2
        * nu
        * nudot
        * i
        * 1e38
        * o.G
        / (t * float(o.C**5))
        * 1e15
    )
    xp = beta * b * si / (n * corr) * (1 + eps)
    advance = (3 * beta**2 / D + second + drag) * n * o.YEAR_DEG
    if np.max(abs(xp - p["x"])) > 1e-11 or np.max(abs(advance - p["advance"])) > 1e-10:
        raise ArithmeticError("timing inversion")
    return dict(
        a=m,
        b=t * b / o.SUN,
        inclination=np.degrees(np.arccos(ci)),
        h3=t * b * z**3 * 1e6,
        gamma=beta**2 * e / n * b * (1 + b) * 1e6,
        theta=theta,
        observed=theta - 1e6 * eps,
        eps=1e6 * eps,
        zeta=z,
        spin=omega * o.YEAR_DEG,
        drag=drag * n * o.YEAR_DEG,
        second=second * n * o.YEAR_DEG,
        x_error=xp - p["x"],
        quad=quad,
        loss=loss,
        decay=quad + loss,
        i38=i,
        phase=np.degrees(phi),
        delta=np.degrees(p["delta"]),
        **({"spin_calibration": (nu, nudot)} if "spin_calibration" in p else {}),
    )


def evaluate(q, steps, details=False):
    # The final row is the nominal state at zeta=.911. Keep separate from grid counts.
    line = records.sightline()
    low, high = line["range"]
    gamma, theta = q["gamma"], q["observed"]
    mixed = (
        (abs(q["h3"] - 4.97) <= 0.24)
        & (q["decay"] + high >= -5286)
        & (q["decay"] + low <= -5278)
    )
    base = mixed & (abs(gamma - 3593.1) <= 6.6) & (abs(theta - 5) <= 4.6)
    shown = singha.classify(theta, gamma)
    passed = base & (shown > 0)
    fixed = {
        k: abs(q["decay"] + v["external_fs"] + 5282) <= 4
        for k, v in line["markers"].items()
    }
    keep = slice(-steps - 1, -1)

    def count(mask):
        return int(np.count_nonzero(mask[:-1]))

    def span(mask):
        return extent(q["zeta"][mask]) if np.any(mask) else None

    def state(j):
        if j is None:
            return None
        row = {k: float(v[j]) for k, v in q.items()}
        row["z"] = {
            "h3": (row["h3"] - 4.97) / 0.12,
            "gamma": (row["gamma"] - 3593.1) / 3.3,
            "theta": (row["observed"] - 5) / 2.3,
            "zeta": (row["zeta"] - 0.911) / 0.006,
            "old_gamma": (row["gamma"] - 3586) / 0.9,
        }
        row["z"].update(
            {
                k: (row["decay"] + v["external_fs"] + 5282) / 2
                for k, v in line["markers"].items()
            }
        )
        return row

    result = dict(
        count=len(theta) - 1,
        table=count(base),
        match98=count(passed),
        touched=count(base & (shown == 0)),
        central=int(passed[keep].sum()),
        window=span(passed),
        central_window=span(passed & (np.arange(len(theta)) >= len(theta) - 1 - steps)),
        ranges={
            k: extent(q[k]) for k in ("eps", "observed", "gamma", "delta", "decay")
        },
        markers={k: count(passed & v) for k, v in fixed.items()},
        nominal=state(-1),
        first_match=state(np.flatnonzero(passed)[0]) if passed.any() else None,
        adverse=count(passed & fixed["NE2025"]),
    )
    if details:
        result.update(
            match39=count(base & (singha.classify(theta, gamma, 0) > 0)),
            match86=count(base & (singha.classify(theta, gamma, 1) > 0)),
            no_aberration=count(
                mixed
                & (abs(gamma - 3593.1) <= 6.6)
                & (abs(q["theta"] - 5) <= 4.6)
                & (singha.classify(q["theta"], gamma) > 0)
            ),
            old_gamma=count(mixed & (abs(gamma - 3586) <= 1.8)),
        )
    return result


def packet(law, shape, radius, solution, size=32768, steps=STEPS):
    rad = radius * 100.0
    # Wider than the initial mass excursions of the fixed-point iteration.
    mass = np.linspace(1.31, 1.37, 9)
    values = []
    total = 9 + len(MODELS) * len(EPOCHS)
    for j, m in enumerate(mass):
        t = float(m) * o.SUN
        w = o.rotation.profile(t * o.C / rad, shape, law, size)
        values.append(w["inertia"] * t * o.C**3 / o.G * rad**2 / 1e38)
        report(j + 1, total, "shells and projections")
    table = np.polynomial.Chebyshev.fit(mass[::2], values[::2], 4)
    check = float(max(abs(table(mass[1::2]) - values[1::2])))
    if check > 2e-8:
        raise ArithmeticError("stellar calibration")

    def inertia(m):
        if min(m) < mass[0] or max(m) > mass[-1]:
            raise ValueError("outside mass range")
        return table(m)

    params = grid(solution, steps)
    models = {}
    for j, name in enumerate(MODELS):
        result = {}
        for k, epoch in enumerate(EPOCHS):
            q = solve(params, name, inertia, epoch)
            result[epoch] = evaluate(q, steps, epoch == "middle")
            report(10 + j * len(EPOCHS) + k, total, "shells and projections")
        main = result.pop("middle")
        models[name] = dict(main, epochs=result)
    return dict(
        key=[law, shape, radius, solution],
        steps=steps,
        size=size,
        models=models,
        error=check,
    )


def reduce(packets):
    todo = {(*k, u) for k in stars.GRID for u in ANGLES}
    cells = {}
    for p, files in packets:
        key = tuple(p[k] for k in ("law", "shape", "radius", "solution"))
        r = files["eccentric.json"]
        if (
            key not in todo
            or list(key) != r["key"]
            or r["size"] != 32768
            or r["steps"] != STEPS
        ):
            raise ValueError("settings")
        todo.remove(key)
        cells[key] = r
    if todo:
        raise ValueError("incomplete orientations")

    def summary(rows):
        if any(r["count"] != 17 * 9 * STEPS for r in rows):
            raise ValueError("partial geometry grid")
        x = dict(
            totals={
                k: sum(r[k] for r in rows)
                for k in ("count", "table", "match98", "touched", "central", "adverse")
            },
            structures=sum(r["match98"] > 0 for r in rows),
            central_structures=sum(r["central"] > 0 for r in rows),
            windows=(
                extent([r["window"] for r in rows if r["window"]])
                if any(r["window"] for r in rows)
                else None
            ),
            ranges={
                k: extent([r["ranges"][k] for r in rows]) for k in rows[0]["ranges"]
            },
            markers={k: sum(r["markers"][k] for r in rows) for k in rows[0]["markers"]},
        )
        if "match39" in rows[0]:
            x.update(
                details={
                    k: sum(r[k] for r in rows)
                    for k in ("match39", "match86", "no_aberration", "old_gamma")
                }
            )
        return x

    results = {}
    for n in MODELS:
        results[n] = {}
        for u in ANGLES:
            rows = [cells[(*k, u)]["models"][n] for k in stars.GRID]
            results[n][str(u)] = dict(
                summary(rows),
                epochs={
                    k: summary([r["epochs"][k] for r in rows])
                    for k in rows[0]["epochs"]
                },
                example=cells["stress", "smooth", 120, u]["models"][n]["nominal"],
            )
    return dict(
        models=results,
        error=max(r["error"] for r in cells.values()),
        distance=records.sightline(),
    )


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("eccentric", packet(args[0], args[1], int(args[2]), int(args[3])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-eccentric")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
