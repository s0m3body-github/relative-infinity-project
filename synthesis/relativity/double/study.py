"""Couple the measured orbit to a finite material model and replay one revolution."""

from itertools import product
import math
import sys
from pathlib import Path
from . import orbit as o
from synthesis.relativity.motion import rotation
from rip_queue.progress import report

BUILD = Path(__file__).resolve().parents[3] / "build/double-parity"
GRID = tuple(product(rotation.LAWS, rotation.SHAPES, rotation.RADII))


def describe(i, q):
    gamma = o.bounds("gamma")
    decay = o.bounds("decay")
    return dict(
        i38=i,
        q=q,
        z=o.signed(q),
        clock=[(g - q["motion"]) / q["potential"] for g in gamma],
        flux=sorted(1 + (v - q["decay"]) / q["quadrupole"] for v in decay),
    )


def star(law, shape, radius, size, controls):
    """Fixed point with the same moment of inertia for spin loss and precession."""
    rad = radius * 100.0
    i = 1.28
    for _ in range(10):
        q = o.solve(i, **controls)
        seconds = q["mass_a"] * o.SUN
        p = rotation.profile(seconds * o.C / rad, shape, law, size)
        new = p["inertia"] * seconds * o.C**3 / o.G * rad**2 / 1e38
        if abs(new - i) < 1e-11:
            return dict(
                describe(i, q),
                error=abs(new - i),
                balance=p["balance"],
                min_lapse=p["min_lapse"],
            )
        i = new
    raise ArithmeticError("stellar inertia did not converge")


def inverse(i, **controls):
    """Drop both Shapiro shapes. Profile the other targets with x and advance fixed."""

    def value(x, k):
        return o.reading(o.solve(i, angle=x, **controls), k)

    lo, hi = o.ALL_GEOMETRY

    def invert(k, target):
        a, b = lo, hi
        sign = 1 if value(b, k) > value(a, k) else -1
        if sign * (value(a, k) - target) >= 0:
            return a
        if sign * (value(b, k) - target) <= 0:
            return b
        for _ in range(42):
            m = (a + b) / 2
            if sign * (value(m, k) - target) > 0:
                b = m
            else:
                a = m
        return (a + b) / 2

    limit = {}
    for k in o.TARGETS:
        vs = [value(lo + j * (hi - lo) / 32, k) for j in range(33)]
        if not (sorted(vs) == vs or sorted(vs, reverse=True) == vs):
            raise ArithmeticError("nonmonotone tilt scan")
        low, high = o.bounds(k)
        if max(vs) < low or min(vs) > high:
            limit[k] = None
        else:
            limit[k] = sorted(invert(k, v) for v in (low, high))
    joint = None
    if all(limit.values()):
        a, b = max(v[0] for v in limit.values()), min(v[1] for v in limit.values())
        if a <= b:
            joint = [a, b]
    measured = o.DATA["gamma"][0]
    middle = invert("gamma", measured)
    return dict(
        limit,
        joint=joint,
        central_gamma=middle if abs(value(middle, "gamma") - measured) < 1e-8 else None,
    )


def time_domain(q, count):
    """Midpoint integration in eccentric anomaly. All derivatives use mean time."""
    if count % 4 or count < 4:
        raise ValueError("whole quarter orbits required")
    e = o.E
    beta = q["beta"]
    b = q["mass_b"] / (q["mass_a"] + q["mass_b"])
    dt = 2 * math.pi / count
    f = math.sqrt(1 - e * e)
    work, clock = [], []
    for k in range(count):
        u = (k + 0.5) * dt
        z, w = math.cos(u), math.sin(u)
        r = 1 - e * z
        x, y = z - e, f * w
        vx, vy = -w / r, f * z / r
        ax, ay = -x / r**3, -y / r**3
        h = 3 * (x * vx + y * vy) / r**5
        jx, jy = -vx / r**3 + h * x, -vy / r**3 + h * y
        xx = 2 * x * jx + 6 * vx * ax
        yy = 2 * y * jy + 6 * vy * ay
        xy = x * jy + y * jx + 3 * (vx * ay + vy * ax)
        work.append(r * (xx**2 + yy**2 + 2 * xy**2 - (xx + yy) ** 2 / 3))
        if k < count // 4:
            potential = b * (1 / r - 1)
            motion = b * b * ((vx**2 + vy**2) - 1) / 2
            clock.append(r * (potential + motion))
    # Leading logarithmic propagation across the companion potential.
    s = math.cos(math.radians(q["tilt"]))

    def ray(sign):
        return -2 * b * beta**3 / o.N * math.log(1 - sign * s) * 1e6

    return dict(
        gamma=1e6 * beta**2 / o.N * dt * math.fsum(clock),
        quadrupole=-6
        * math.pi
        * rotation.SHEAR
        * b
        * (1 - b)
        * beta**5
        * math.fsum(work)
        / count
        * 1e12,
        range=(ray(1) - ray(-1)) / (2 * math.log((1 + s) / (1 - s))),
    )


def trial(law, shape, radius, sizes=rotation.SIZES):
    runs = {}
    for j, size in enumerate(sizes):
        runs[str(size)] = star(law, shape, radius, size, o.controls("common"))
        report(j + 1, len(sizes) + 4, "stellar solves and orbit")
    main = runs[str(sizes[-1])]
    other = {}
    for j, source in enumerate(["kramer", "hu"]):
        other[source] = star(law, shape, radius, sizes[-1], o.controls(source))
        report(len(sizes) + j + 1, len(sizes) + 4, "stellar solves and orbit")
    other["truncated"] = star(
        law, shape, radius, sizes[-1], dict(o.controls("common"), **o.TRUNCATED)
    )
    report(len(sizes) + 3, len(sizes) + 4, "stellar solves and orbit")
    q = main["q"]
    path = {str(n): time_domain(q, n) for n in (128, 2048, 32768)}
    blind = inverse(other["kramer"]["i38"])
    report(len(sizes) + 4, len(sizes) + 4, "stellar solves and orbit")
    return dict(
        parameters=[law, shape, radius], mesh=runs, other=other, path=path, blind=blind
    )


def reduce(packets):
    rows = {}
    for p, files in packets:
        key = p["law"], p["shape"], p["radius"]
        row = files["orbit.json"]
        if key in rows or list(key) != row["parameters"]:
            raise ValueError("wrong star")
        rows[key] = row
    if set(rows) != set(GRID):
        raise ValueError("missing structure choices")

    def extent(items):
        data = list(items)
        return [min(data), max(data)]

    result = {}
    for law in (*rotation.LAWS, "all"):
        cells = [rows[k] for k in GRID if law in ("all", k[0])]
        fine = [r["mesh"][str(rotation.SIZES[-1])] for r in cells]
        if (
            max(r["error"] for r in fine) > 1e-10
            or max(r["balance"] for r in fine) > 1e-11
        ):
            raise ArithmeticError("shell convergence")
        result[law] = dict(
            count=len(cells),
            i38=extent(r["i38"] for r in fine),
            truncated_failures=[
                dict(parameters=r["parameters"], z=r["other"]["truncated"]["z"])
                for r in cells
                if any(abs(r["other"]["truncated"]["z"][k]) > 2 for k in o.MAIN)
            ],
            common=sum(all(abs(r["z"][k]) <= 2 for k in o.MAIN) for r in fine),
            kramer=sum(
                all(abs(r["other"]["kramer"]["z"][k]) <= 2 for k in o.TARGETS)
                for r in cells
            ),
            hu=sum(
                all(abs(r["other"]["hu"]["z"][k]) <= 2 for k in o.TARGETS)
                for r in cells
            ),
            lower_tight=sum(abs(r["z"]["spin_iterative"]) <= 2 for r in fine),
            z={k: extent(r["z"][k] for r in fine) for k in o.DATA},
            forecasts={k: extent(r["q"][k] for r in fine) for k in fine[0]["q"]},
            common_factors={
                k: [max(r[k][0] for r in fine), min(r[k][1] for r in fine)]
                for k in ("flux", "clock")
            },
            i38_change=max(
                abs(r["mesh"]["4096"]["i38"] - r["mesh"]["32768"]["i38"]) for r in cells
            ),
            orbit_error={
                k: max(
                    abs(r["path"]["32768"][k] - r["mesh"]["32768"]["q"][k])
                    for r in cells
                )
                for k in ("gamma", "quadrupole", "range")
            },
            blind_feasible=sum(r["blind"]["joint"] is not None for r in cells),
            blind_upper=(
                extent(r["blind"]["joint"][1] for r in cells if r["blind"]["joint"])
                if any(r["blind"]["joint"] for r in cells)
                else None
            ),
        )
    if any(
        v > tol
        for v, tol in zip(
            (result["all"]["orbit_error"][k] for k in ("gamma", "quadrupole", "range")),
            (1e-6, 1e-11, 1e-11),
        )
    ):
        raise ArithmeticError("phase integration")
    return dict(summary=result, bounds=o.spin_bounds())


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("orbit", trial(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("double-orbit")
        evidence("orbits", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
