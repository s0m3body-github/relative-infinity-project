"""Transfer the Earth angular calibration across a common family of binary orbits."""

from itertools import product
import sys
import numpy as np
from . import orbit as o, study as s
from rip_queue.progress import report


def extent(x):
    return [float(np.min(x)), float(np.max(x))]


def corners():
    frame = o.spin_bounds()
    limits = [
        o.common("x"),
        o.common("advance"),
        o.common("zs"),
        (o.DAYS - 2e-12, o.DAYS + 2e-12),
        (o.E - 2 * 61e-9, o.E + 2 * 61e-9),
        frame["current"],
        frame["transport"],
    ]
    pts = list(product(*limits))
    pts.append([sum(v) / 2 for v in limits[:5]] + [1, 1])
    x, advance, z, days, e, c, g = np.array(pts).T
    return np.array([o.tilt(v) for v in z]), dict(
        x=x, advance=advance, n=2 * np.pi / (days * 86400), e=e, current=c, transport=g
    )


def scan(law, shape, radius, size=32768):
    rad = radius * 100.0
    # Bounded tabulation only in the neighbourhood of the observed A mass.
    mass = np.linspace(1.336, 1.339, 9)
    values = []
    for j, m in enumerate(mass):
        t = float(m) * o.SUN
        p = o.rotation.profile(t * o.C / rad, shape, law, size)
        values.append(p["inertia"] * t * o.C**3 / o.G * rad**2 / 1e38)
        report(j + 1, 12, "mass samples and angle inversion")
    tab = np.polynomial.Chebyshev.fit(mass[::2], values[::2], 4)
    check = float(max(abs(tab(mass[1::2]) - values[1::2])))
    if check > 2e-8:
        raise ArithmeticError("inertia interpolation")
    angle, params = corners()
    errors = []

    def linked(angles, **terms):
        i = 1.28
        for _ in range(6):
            q = o.solve(i, angle=angles, mp=np, **params, **terms)
            m = q["mass_a"]
            if np.min(m) < mass[0] or np.max(m) > mass[-1]:
                raise ValueError("outside mass table")
            next_i = tab(m)
            if np.max(abs(next_i - i)) < 1e-11:
                errors.append(float(np.max(abs(next_i - i))))
                return q
            i = next_i
        raise ArithmeticError("coupled mass projection")

    q = linked(angle)
    z = o.signed(q, np)
    if (
        np.max(abs(q["x"] - params["x"])) > 1e-13
        or np.max(abs(q["advance"] - params["advance"])) > 1e-11
    ):
        raise ArithmeticError("orbit inversion")
    passes = np.logical_and.reduce([abs(z[k]) <= 2 + 1e-7 for k in o.MAIN])
    truncated = o.signed(linked(angle, **o.TRUNCATED), np)
    tr_pass = np.logical_and.reduce([abs(truncated[k]) <= 2 + 1e-7 for k in o.MAIN])
    clock = [(v - q["motion"]) / q["potential"] for v in o.bounds("gamma")]
    flux = [1 + (v - q["decay"]) / q["quadrupole"] for v in reversed(o.bounds("decay"))]
    report(10, 12, "mass samples and angle inversion")
    # Discard both shape readings as constraints. Every other control persists.
    grid = np.linspace(*o.ALL_GEOMETRY, 33)[:, None]
    check_q = linked(grid)
    for k in o.TARGETS:
        diff = np.diff(o.reading(check_q, k), axis=0)
        if not (np.all(diff > 0) or np.all(diff < 0)):
            raise ArithmeticError("check response curve")

    def score(a):
        err = o.signed(linked(a), np)
        return np.maximum.reduce([abs(err[k]) for k in o.TARGETS])

    low = np.full_like(angle, grid[0, 0])
    high = np.full_like(angle, grid[-1, 0])
    if not (np.all(score(low) < 2) and np.all(score(high) > 2)):
        raise ArithmeticError("angle bracket")
    report(11, 12, "mass samples and angle inversion")
    for _ in range(36):
        mid = (low + high) * 0.5
        ok = score(mid) <= 2
        low, high = np.where(ok, mid, low), np.where(ok, high, mid)
    target_z = o.signed(linked(low), np)
    active = np.argmax([abs(target_z[k]) for k in o.TARGETS], axis=0)
    report(12, 12, "mass samples and angle inversion")
    return dict(
        parameters=[law, shape, radius],
        resolution=size,
        trials=len(angle),
        pass_count=int(sum(passes)),
        truncated_count=int(sum(tr_pass)),
        truncated_z={k: extent(x) for k, x in truncated.items()},
        common_eclipse_tight=int(sum(passes & (abs(z["spin_iterative"]) <= 2))),
        table_error=check,
        orbit_error=max(errors),
        blind_limit=extent(low),
        limiting={k: int(sum(active == j)) for j, k in enumerate(o.TARGETS)},
        angle_width=float(np.max(high - low)),
        z={k: extent(x) for k, x in z.items()},
        clock=[float(max(clock[0])), float(min(clock[1]))],
        flux=[float(max(flux[0])), float(min(flux[1]))],
    )


def reduce(packets):
    rows = {}
    for p, files in packets:
        key = p["law"], p["shape"], p["radius"]
        r = files["transfer.json"]
        if key in rows or r["parameters"] != list(key) or r["trials"] != 129:
            raise ValueError("wrong grid")
        rows[key] = r
    if set(rows) != set(s.GRID) or len({r["resolution"] for r in rows.values()}) != 1:
        raise ValueError("wrong structure table")
    items = list(rows.values())
    return dict(
        resolution=items[0]["resolution"],
        totals={
            k: sum(r[k] for r in items)
            for k in ("trials", "pass_count", "truncated_count", "common_eclipse_tight")
        },
        truncated_sensitive=[
            dict(
                star=r["parameters"],
                passed=r["truncated_count"],
                decay=r["truncated_z"]["decay"],
            )
            for r in sorted(items, key=lambda r: r["parameters"])
            if r["truncated_count"] < r["trials"]
        ],
        worst={
            k: max(r[k] for r in items)
            for k in ("table_error", "orbit_error", "angle_width")
        },
        common={
            k: [max(r[k][0] for r in items), min(r[k][1] for r in items)]
            for k in ("clock", "flux")
        },
        limiting={k: sum(r["limiting"][k] for r in items) for k in o.TARGETS},
        blind_limit=extent([r["blind_limit"] for r in items]),
        z={k: extent([r["z"][k] for r in items]) for k in o.DATA},
    )


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "scan":
        evidence("transfer", scan(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("double-transfer")
        result = reduce(packets)
        if result["resolution"] != 32768:
            raise ValueError("incorrect production grid")
        evidence("transfer-summary", dict(result, inputs=hashes))
    elif action == "local":
        from .review import save, job_budget

        job_budget.enter()
        size = int(args[0])
        packets = []
        for law, shape, radius in s.GRID:
            r = scan(law, shape, radius, size)
            save(f"transfer-{size}-{law}-{shape}-{radius}", r)
            packets.append(
                (dict(law=law, shape=shape, radius=radius), {"transfer.json": r})
            )
        result = reduce(packets)
        save(f"local-transfer-{size}", result)
        print(result)
        return
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
