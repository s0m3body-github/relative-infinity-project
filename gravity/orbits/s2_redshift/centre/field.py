"""Finite radial exchange. A causal extension of the static law, conditional on storage."""

import csv, sys
from itertools import product
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from . import dynamics as d

STORAGE = ("uniform", "optical")
LEVELS = (512, 1024, 2048, 4096)
LOADS = ("0.25", "1")
STRENGTHS = ("-0.05", "-0.001", "0.00001", "0.001", "0.05")
SITES = np.array([6.0, 9.0, 12.0])


def flux(r, u):
    return r[:-1] * r[1:] * np.diff(u) / (r[1] - r[0])


def index(law, storage, u):
    if storage == "uniform":
        return 1.0
    f, h, *_ = d.local(law, u)
    return h / f


def wave(law, storage, n, q, amp):
    if storage not in STORAGE or n not in LEVELS:
        raise ValueError("Invalid mesh")
    r = np.linspace(2.0, 34.0, n + 1)
    h = r[1] - r[0]
    dt = h / 4
    steps = int(round(12 / dt))
    ids = np.rint((SITES - r[0]) / h).astype(int)
    u = q / r
    f0 = d.local(law, u[ids])[0]
    t = np.arange(steps + 1) * dt
    records = np.zeros((3, steps + 1))
    w = (r - 5) / 0.5
    shape = np.maximum(0.0, 1 - w * w)
    delta = amp * shape**5 / r
    v = 20 * amp * w * shape**4 / r
    mass = h * r[1:-1] ** 2

    def energy(x, v):
        return float((np.dot(flux(r, x), np.diff(x)) + np.dot(mass, v[1:-1] ** 2)) / 2)

    def force(x):
        return np.diff(flux(r, x)) / (mass * index(law, storage, (u + x)[1:-1]))

    initial = energy(delta, v)
    defect = 0.0
    records[:, 0] = d.local(law, u[ids] + delta[ids])[0] / f0 - 1
    accel = force(delta)
    for k in range(1, steps + 1):
        v[1:-1] += 0.5 * dt * accel
        step = dt * v
        if storage == "optical":
            # Midpoint quadrature for the drift in the unit kinetic coordinate.
            base = u + delta
            jump = step / index(law, storage, base)
            for _ in range(2):
                jump = step / index(law, storage, base + 0.5 * jump)
            delta += jump
        else:
            delta += step
        accel = force(delta)
        v[1:-1] += 0.5 * dt * accel
        records[:, k] = d.local(law, u[ids] + delta[ids])[0] / f0 - 1
        if k % (steps // 32) == 0:
            defect = max(defect, abs(energy(delta, v) - initial))
            report(k, steps, "local field steps")
    if not np.all(np.isfinite(records)):
        raise ArithmeticError("Unstable field")

    def time(start, site, channel):
        return quad(lambda r: index(law, channel, q / r), start, site, epsabs=1e-12)[0]

    arrival = [time(5, x, storage) for x in SITES]
    optical = [time(5, x, "optical") for x in SITES]
    peaks = []
    early = 0.0
    for site, center, trace in zip(SITES, arrival, records):
        signal = np.abs(trace)
        if not signal.max():
            peaks.append(None)
            continue
        k = np.argmax(signal * (abs(t - center) < 0.9))
        if not 0 < k < steps:
            raise ArithmeticError("Peak outside observation")
        a, b, c = signal[k - 1 : k + 2]
        peaks.append(float(t[k] + dt * (a - c) / (2 * (a - 2 * b + c))))
        early = max(
            early,
            float(signal[t < time(5.5, site, storage) - 0.1].max() / signal.max()),
        )
    return dict(
        energy=initial,
        defect=defect / initial if initial else 0.0,
        early=early,
        peak_times=peaks,
        arrival=arrival,
        optical=optical,
        traces=records[:, :: n // 512].tolist(),
    )


def controls(law):
    from gravity.orbits.mercury import orbit
    from gravity.solar_deflection import records

    gamma = int(d.local(law, 0.0)[3])
    beta = 0.5 if law == "quadratic" else 1.0
    ranges = None
    if gamma == 1 and beta == 1:
        ranges = [
            dict(
                utc=k[0],
                tx=k[1],
                rx=k[2],
                signed=float(values[1] - values[0]),
                gr=float(values[2] - values[0]),
            )
            for k, values in orbit.station_records(1, 1)
        ]
    excess = float(d.critical(law)[1] / (3 * np.sqrt(3)) - 1)
    with (
        Path(__file__).resolve().parents[3]
        / "spherical_collapse/exchange/data/sgra.csv"
    ).open() as stream:
        shadow = [
            dict(
                row,
                excess=excess,
                inside=float(row["credible68_low"])
                <= excess
                <= float(row["credible68_high"]),
            )
            for row in csv.DictReader(stream)
        ]
    return dict(
        beta=beta,
        gamma=gamma,
        advance=float(orbit.precession(beta, gamma)),
        ranges=ranges,
        eclipses=records.limb_report(gamma)["comparison"]["points"],
        shadow=shadow,
    )


def panel(law, storage, packets):
    expected = set(product(LOADS, STRENGTHS, LEVELS))
    if (
        len(packets) != len(expected)
        or {(p["load"], p["strength"], p["n"]) for p, f in packets} != expected
        or any(p["law"] != law or p["storage"] != storage for p, f in packets)
    ):
        raise ValueError("Incomplete wave inputs")
    results = {(p["load"], p["strength"], p["n"]): f["wave.json"] for p, f in packets}
    rows = []
    for q, a in product(LOADS, STRENGTHS):
        group = [results[q, a, n] for n in LEVELS]
        contrasts = []
        for x, y in zip(group, group[1:]):
            Y = np.asarray(y["traces"])
            contrasts.append(
                (np.max(abs(Y - x["traces"]), axis=1) / np.max(abs(Y), axis=1)).tolist()
            )
        fine = group[-1]
        rows.append(
            dict(
                load=q,
                strength=a,
                errors=contrasts,
                defects=[x["defect"] for x in group],
                early=[x["early"] for x in group],
                peak_times=fine["peak_times"],
                minus_characteristic=np.subtract(
                    fine["peak_times"], fine["arrival"]
                ).tolist(),
                minus_light=np.subtract(fine["peak_times"], fine["optical"]).tolist(),
            )
        )
    return dict(
        law=law,
        storage=storage,
        rows=rows,
        converged=all(
            max(x["errors"][-1]) < 0.01 and x["defects"][-1] < 0.001 for x in rows
        ),
    )


def combine(packets):
    if len(packets) != len(d.LAWS) * len(STORAGE) or {
        (p["law"], p["storage"]) for p, f in packets
    } != set(product(d.LAWS, STORAGE)):
        raise ValueError("Missing or repeated panels")
    return dict(
        panels=[f["panel.json"] for p, f in packets],
        measured={law: controls(law) for law in d.LAWS},
    )


def main(action, *args):
    if action == "solve":
        law, storage, n, q, a = args
        evidence("wave", wave(law, storage, int(n), float(q), float(a)))
        verdict("diagnostic")
        return
    from rip_queue.parallel_reductions import parents

    if action == "panel":
        packets, hashes = parents("centre-wave")
        out = panel(*args, packets)
        evidence("panel", dict(out, inputs=hashes))
        verdict("diagnostic" if out["converged"] else "gap")
    elif action == "score":
        packets, hashes = parents("centre-wave-panel")
        evidence("comparison", dict(combine(packets), inputs=hashes))
        verdict("diagnostic")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
