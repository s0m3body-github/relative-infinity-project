"""An angular current shared by supported shells, a finite elastic carrier and light."""

import sys
from itertools import product
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from ..motion import rotation as spin

SIZES = (128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768)
LAWS = ("stress", "bare", "unloaded", "oneway")
COMPACT = (1, 10, 20, 32, 38)
POWERS = (1, 2, 3)
SPEEDS = (30, 55, 80)
PULSES = (0, 1)


def geometry(n, c, power, law):
    if not (0 < c < 0.5 and n > 0 and law in LAWS):
        raise ValueError("supported spherical shells")
    # There is a cavity inside the first shell. Every vacuum interval has
    # a calculable radial light time, including the global clock normalization.
    r = np.linspace(0.25, 1.0, n + 1)
    for _ in range(80):
        m = c * r**power
        inside = np.r_[0.0, m[:-1]]
        left = np.sqrt(1 - 2 * inside / r)
        right = np.sqrt(1 - 2 * m / r)
        ratio = right / left
        A = np.r_[np.cumprod(ratio[:0:-1])[::-1], 1.0]
        spans = (
            np.diff(r) + 2 * m[:-1] * np.log1p(np.diff(r) / (r[:-1] - 2 * m[:-1]))
        ) / A[:-1]
        spread = float(np.ptp(spans) / spans.mean())
        if spread < 1e-10:
            break
        old = np.r_[0.0, np.cumsum(spans)]
        r = np.interp(np.linspace(0, old[-1], n + 1), old, r)
    else:
        raise ArithmeticError("optical spacing")
    s = spin.solve(r, m, np.zeros(n + 1), law if law != "oneway" else "stress")
    np.testing.assert_allclose(s.lapse, A * right, rtol=1.0e-11)
    link = 2 * A[:-1] * (r[:-1] ** -3 - r[1:] ** -3)
    return dict(
        r=r,
        m=m,
        lapse=np.array(s.lapse),
        inertia=np.array(s.inertia),
        link=link,
        base=(2 / 3) * r * r * np.array(s.mass),
        feedback=link if law != "oneway" else 0.0 * link,
        dt=float(spans.max()),
        spread=spread,
        max_pressure=float(max(np.divide(s.pressure, s.mass))),
    )


def springs(g, v):
    # Same spring on every branch. The pressureless local inertia is a
    # lower bound on each loaded inertia, giving a conservative CFL step.
    if not 0 < v < 1:
        raise ValueError("strict stability margin")
    h = 1 / g["base"]
    return (2 * v * v / g["dt"] ** 2) / (h[:-1] + h[1:] + g["link"])


def read_incoming(a, b):
    # Gauge links in radians. A carrier steps from the outer to the inner
    # clock along a diagonal. Stream pulses before t=0 in the unperturbed state.
    # Return only comparisons between pulses launched at or after t=0.
    steps, n = b.shape
    path = np.zeros(n + 1)
    readings = []
    for k in range(steps - 1):
        next_path = path + a[k]
        next_path[:-1] = next_path[1:] - b[k + 1]
        if k >= n:
            readings.append(next_path[0] - path[0] - a[k, 0])
        path = next_path
    return np.array(readings)


def evolve(g, v, torque, steps):
    dt = g["dt"]
    n = len(torque)
    if n != len(g["link"]) or not np.any(torque):
        raise ValueError("initial torque")
    K = springs(g, v)
    H = 1 / g["inertia"]
    L = g["link"]
    grav = g["feedback"]
    start = 0.5 * np.dot(torque, torque / K)
    J = np.zeros(n)
    previous = -dt * torque
    instant = np.zeros(steps)
    incoming = np.zeros(steps + n)
    outgoing = np.zeros(steps + n)
    clocks = np.zeros((steps, n + 1)) if n <= 256 else None
    worst = worst_full = balance = 0.0
    # E_{k+1/2} uses the product of successive currents in the potential term.
    for k in range(steps):
        j = np.empty(n + 1)
        j[0] = J[0]
        j[1:-1] = np.diff(J)
        j[-1] = -J[-1]
        balance = max(balance, abs(float(j.sum())))
        hj = grav * J - np.diff(j * H)
        later = 2 * J - previous - dt**2 * K * hj
        if k % max(1, n // 128) == 0 or k == steps - 1:
            vel = (later - J) / dt
            E = 0.5 * (np.dot(later, hj) + np.dot(vel, vel / K))
            worst = max(worst, abs(E / start - 1))
            worst_full = max(
                worst_full, abs((E + 0.5 * np.dot(later, (L - grav) * J)) / start - 1)
            )
        drop = L * J
        instant[k] = -drop.sum()
        incoming[k : k + n] -= drop
        outgoing[k : k + n] += drop[::-1]
        if clocks is not None:
            clocks[k, :n] = dt * np.cumsum(drop[::-1])[::-1]
        previous, J = J, later
    loop_error = None
    if clocks is not None and steps > n:
        phases = np.random.default_rng(216).normal(size=(steps + 1, n + 1)) * dt
        obs = (
            read_incoming(clocks + np.diff(phases, axis=0), np.diff(phases, axis=1))
            / dt
        )
        loop_error = float(max(abs(obs - incoming[n:steps])))
    return dict(
        coordinate=instant,
        incoming=incoming[:steps],
        outgoing=outgoing[:steps],
        loop_error=loop_error,
        energy_error=worst,
        full_energy_error=worst_full,
        spin_error=balance,
        stability_margin=float(1 - dt**2 * np.max(K * (H[:-1] + H[1:] + grav)) / 2),
    )


def run(n, compact, power, speed, pulse, law):
    g = geometry(n, compact / 100, power, law)
    lo, hi = [(0.5, 0.75), (0.75, 0.875)][pulse]
    x = (np.arange(n) + 0.5) / n
    torque = np.zeros(n)
    mask = (x > lo) & (x < hi)
    torque[mask] = np.sin(np.pi * (x[mask] - lo) / (hi - lo)) ** 4
    first = int(n * lo)
    z = evolve(g, speed / 100, torque, 4 * n + 1)
    trace = {}
    for k in ["coordinate", "incoming", "outgoing"]:
        # Report in rates per proper receiver time. Keep signed differences.
        value = z.pop(k) / g["lapse"][-1 if k == "outgoing" else 0]
        if k == "incoming":
            z["pre_signal"] = float(abs(value[: first + 1]).max())
        if k == "coordinate":
            z["early_coordinate"] = float(abs(value[: first + 1]).max())
        trace[k] = value[:: n // 128].tolist()
    return dict(
        z,
        n=n,
        spread=g["spread"],
        crossing=n * g["dt"],
        trace=trace,
        max_pressure=g["max_pressure"],
        inner_lapse=float(g["lapse"][0]),
    )


def packet(compact, power, speed, pulse, law):
    out = []
    for i, n in enumerate(SIZES):
        z = run(n, compact, power, speed, pulse, law)
        if out:
            z["difference"] = {
                k: float(max(abs(np.subtract(v, out[-1]["trace"][k]))))
                for k, v in z["trace"].items()
            }
        out.append(z)
        report(i + 1, len(SIZES), "angular meshes")
    return dict(
        rows=out,
        parameters=dict(
            compact=compact, power=power, speed=speed, pulse=pulse, law=law
        ),
    )


def reduce(packets):
    fields = ("compact", "power", "speed", "pulse", "law")
    expected = set(product(COMPACT, POWERS, SPEEDS, PULSES, LAWS))
    cases = {}
    for p, f in packets:
        data = f["torsion.json"]
        key = tuple(p[k] for k in fields)
        if p != data["parameters"] or [a["n"] for a in data["rows"]] != list(SIZES):
            raise ValueError("settings")
        expected.remove(key)
        cases[key] = data["rows"]
    if expected:
        raise ValueError("incomplete")
    summary = []
    for key, rows in sorted(cases.items()):
        z = rows[-1]
        ref = cases[(*key[:-1], "stress")][-1]
        x = np.array(z["trace"]["incoming"])
        y = np.array(ref["trace"]["incoming"])
        summary.append(
            dict(zip(fields, key))
            | dict(
                worst_energy=max(t["energy_error"] for t in rows),
                full_energy=z["full_energy_error"],
                pre_signal=max(t["pre_signal"] for t in rows),
                spin_error=max(t["spin_error"] for t in rows),
                loop_error=max(
                    t["loop_error"] for t in rows if t["loop_error"] is not None
                ),
                min_margin=min(t["stability_margin"] for t in rows),
                early_coordinate=z["early_coordinate"],
                peak=float(abs(x).max()),
                minus_stress=float(abs(x - y).max()),
                difference=[t["difference"]["incoming"] for t in rows[1:]],
                crossing=z["crossing"],
                max_pressure=z["max_pressure"],
            )
        )
    return dict(
        summary=summary, example={k: cases[(32, 1, 80, 1, k)][-1] for k in LAWS}
    )


def main(action, *args):
    if action == "solve":
        value = packet(*map(int, args[:4]), args[4])
        evidence("torsion", value)
    elif action == "score":
        records, hashes = parents("transfer-torsion")
        evidence("comparison", dict(reduce(records), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
