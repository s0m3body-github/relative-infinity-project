"""Require one J0651 state per test. Profile spin analytically after optical calibration."""

import csv
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import qmc
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap.eclipse import (
    clocks as c,
)

ec = c.J0651
P = c.optical.early_clock()[1]
RESULTS = Path(c.optical.__file__).parent / "quadrature" / "results"
MATERIAL = {
    "common": ("secondary", "secondary"),
    "uniform": ("compact", "compact"),
    **{key: (key, "secondary") for key in ("577", "581", "582")},
}
CAL = {"brown": c.BROWN, "original": c.BROAD}
GEMINI = ("roche", "free_modulation")
BLOCKS = 8


@cache
def calibrations():
    return ec.extended_calibration(P)[1], ec.reduction("journal")[3]


def quadratic(cal):
    x = np.array(cal["d"]) * 1e-12
    y = np.array(cal["observed"])
    u, v = np.linalg.solve(cal["cov"], np.column_stack([x, y])).T
    return [float(x @ u), float(-2 * y @ u), float(y @ v)]


def interval(cal):
    a, b, d = quadratic(cal)
    disc = b * b - 4 * a * (d - ec.THRESHOLD[len(cal["d"])])
    if disc < 0:
        return None
    return [(-b - np.sqrt(disc)) / (2 * a), (-b + np.sqrt(disc)) / (2 * a)]


@cache
def survey():
    data = c.survey_record.report()["standard"]["metrics"]
    return [data["observed_low"], data["observed_high"]]


def box(cal, block):
    ranges = np.array((*CAL[cal], (84.4, 2.3)))
    u = qmc.Sobol(5, scramble=True, seed=16122026 + block).random_base2(13)
    return ranges[:, 0] + (4 * u - 2) * ranges[:, 1]


def geometry(k1, k2, r1, r2, inc):
    v = c.optical.projected_orbit(k1, k2, inc)
    a = P * v / (2 * np.pi * ec.R_SUN_SECONDS)
    m = c.optical.primary_mass(P, k1, k2, inc)
    return [m, m * k1 / k2, a * r1, a * r2, inc]


def optical(case):
    a = json.loads((RESULTS / (case + "-geometry.json")).read_text())
    hold = json.loads((RESULTS / "held-cycles.json").read_text())
    rows = []
    for name, y in [
        ("best", a["best"]),
        ("fixed-331", a["trials"]["331.1"]["optical"]),
    ] + [
        ("reserved/" + key, hold["fits"][case + "/" + key]["calibration"])
        for key in ("free", "low", "high")
    ]:
        z = y["theta"]
        rows.append((name, geometry(z[9], y["k2"], *z[:3])))
    with (RESULTS / (case + "-draws.csv")).open() as stream:
        for x in csv.DictReader(stream):
            rows.append(
                (
                    x["assumption"] + "/" + x["draw"],
                    geometry(*(float(x[k]) for k in ("k1", "k2", "r1", "r2", "incl"))),
                )
            )
    if len(rows) != 405 or len(set(k for k, g in rows)) != 405:
        raise ValueError("Incomplete optical controls")
    return rows


def photometry(case):
    with (RESULTS / "cycle-predictions.csv").open() as stream:
        held = [x for x in csv.DictReader(stream) if x["sample"] == "held"]
    if len(held) != 157:
        raise ValueError("Reserved fluxes changed")
    result = {}
    for key in ("free", "low", "high"):
        delta = [float(x[case + "/" + key]) - float(x["relative_flux"]) for x in held]
        result[key] = dict(
            signed=delta,
            square=sum((d / float(x["error"])) ** 2 for d, x in zip(delta, held)),
        )
    return result


def power(rows, name):
    x, y, a, b, _ = rows.T
    omega = 2 * np.pi / P
    axis = (ec.T_SUN * (x + y) / omega**2) ** (1 / 3) / ec.R_SUN_SECONDS
    z0 = z1 = feedback = 0.0
    for mass, other, radius, model in zip((x, y), (y, x), (a, b), MATERIAL[name]):
        inertia, periods, weights, rms = c.orbits.load(model)
        phi = 2 * omega * np.sqrt((ec.R_SUN_SECONDS * radius) ** 3 / (ec.T_SUN * mass))
        feedback += 3 * inertia * (radius / axis) ** 2 * (x + y) / other
        w = other / (x + y)
        z0 += w * np.exp(-1j * phi * rms)
        z1 += w * (np.exp(-1j * np.outer(phi, periods)) @ np.asarray(weights))
    if np.any((feedback <= 0) | (feedback >= 1)):
        raise ValueError("Nonphysical feedback")
    ref = (
        -1e12
        * (192 * np.pi / 5)
        * (omega * ec.T_SUN) ** (5 / 3)
        * x
        * y
        / (x + y) ** (1 / 3)
    )
    result = {"gr": ref}
    for law, beta in (("quarter", 0.25), ("junction", 0.25 * ((x - y) / (x + y)) ** 2)):
        for mode, z in (("rms", z0), ("spectrum", z1)):
            result[law + "-" + mode] = (
                ref
                * c.orbits.old.prior.binary.relative_power()
                * abs(1 - beta + beta * z) ** 2
            )
    return result, feedback


def evaluate(name, cal, block):
    ids = None
    if cal in GEMINI:
        ids, data = zip(*optical(cal))
        rows = np.array(data)
    else:
        rows = box(cal, block)
    rates, feedback = power(rows, name)
    a, b, r, s, i = rows.T
    v = (
        299792.458
        * np.sin(np.deg2rad(i))
        * (2 * np.pi * ec.T_SUN * (a + b) / P) ** (1 / 3)
    )
    k1, k2 = v * b / (a + b), v * a / (a + b)
    velocity = (abs(k1 - 616.9) <= 10) & (abs(k1 - 616.6) <= 27.8)

    def inside(key):
        mu, sd = np.array(CAL[key]).T
        return (np.abs(rows[:, :4] - mu) <= 2 * sd).all(axis=1)

    both = velocity & inside("original") & inside("brown") & (abs(i - 84.4) <= 4.6)
    eight, eleven = calibrations()
    lo = max(interval(eight)[0], survey()[0])
    hi = min(interval(eight)[1], survey()[1])
    if not lo < hi < 0:
        raise ValueError("Recheck clock intersection")
    # r(s) = r(0)/(1-sF) decreases monotonically. Require one spin for both clocks.
    windows = {
        k: (
            np.maximum(0, (1 - r / hi) / feedback),
            np.minimum(1, (1 - r / lo) / feedback),
        )
        for k, r in rates.items()
    }
    gro, grh = windows["gr"]
    summary = {}

    def point(j, spin):
        state = rows[j].tolist()
        result = dict(
            geometry=state,
            k1=float(k1[j]),
            k2=float(k2[j]),
            spin=float(spin),
            scores={},
        )
        for law, r0 in rates.items():
            r = float(r0[j] / (1 - feedback[j] * spin))
            item = dict(
                rate=r,
                survey_signed_from_mid=r - sum(survey()) / 2,
                survey_inside=survey()[0] <= r <= survey()[1],
            )
            for label, record in (("eight", eight), ("eleven", eleven)):
                z = ec.evaluate(record, r * 1e-12, 0)
                item[label] = dict(
                    square=z["joint_square"],
                    limit=z["threshold"],
                    signed=z["residuals_s"],
                )
            result["scores"][law] = item
        return result

    for law, (l, h) in windows.items():
        feasible = both & (l <= h)
        same = feasible & (np.maximum(l, gro) <= np.minimum(h, grh))
        entry = dict(
            timing=int(sum(l <= h)),
            linked=int(sum(feasible)),
            shared_with_gr=int(sum(same)),
        )
        for key, mask in (("first", feasible), ("common", same)):
            if np.any(mask):
                j = int(np.flatnonzero(mask)[0])
                spin = (
                    (max(l[j], gro[j]) + min(h[j], grh[j])) / 2
                    if key == "common"
                    else (l[j] + h[j]) / 2
                )
                entry[key] = dict(index=j, **point(j, spin))
        summary[law] = entry
    out = dict(
        material=name,
        cal=cal,
        block=block,
        samples=len(rows),
        linked=int(sum(both)),
        summary=summary,
    )
    if ids:
        out["photometry"] = photometry(cal)
        out["calibrations"] = [
            dict(
                id=k,
                geometry=rows[j].tolist(),
                linked=bool(both[j]),
                k1=float(k1[j]),
                k2=float(k2[j]),
                spin={
                    law: [float(l[j]), float(h[j])] if l[j] <= h[j] else None
                    for law, (l, h) in windows.items()
                },
                rate0={law: float(r[j]) for law, r in rates.items()},
                feedback=float(feedback[j]),
            )
            for j, k in enumerate(ids)
        ]
    return out


def combine(packets):
    expected = set(product(MATERIAL, CAL, range(BLOCKS))) | set(
        product(MATERIAL, GEMINI, [0])
    )
    totals = {}
    for p, f in sorted(packets, key=lambda v: v[0]["block"]):
        z = f["binary.json"]
        key = (z["material"], z["cal"], z["block"])
        if key not in expected or any(z[k] != v for k, v in p.items()):
            raise ValueError("Unexpected calibration")
        expected.remove(key)
        group = totals.setdefault("/".join(key[:2]), dict(samples=0, linked=0, laws={}))
        for label in ("samples", "linked"):
            group[label] += z[label]
        for law, score in z["summary"].items():
            record = group["laws"].setdefault(
                law, dict(timing=0, linked=0, shared_with_gr=0)
            )
            for k in ("timing", "linked", "shared_with_gr"):
                record[k] += score[k]
            for k in ("first", "common"):
                if k in score:
                    record.setdefault(k, dict(block=key[2], **score[k]))
        if z["cal"] in GEMINI:
            group["fixed"] = z["calibrations"][:5]
            group["bootstrap"] = {
                name: {
                    law: sum(
                        r["linked"] and r["spin"][law] is not None
                        for r in z["calibrations"]
                        if r["id"].startswith(name + "/")
                    )
                    for law in z["summary"]
                }
                for name in ("optical_K2", "fixed_331.1")
            }
    if expected:
        raise ValueError("Missing stellar samples")
    return dict(
        results=totals,
        survey=survey(),
        timing=[
            dict(quadratic=quadratic(ca), band=interval(ca)) for ca in calibrations()
        ],
        controls=dict(
            hot=c.gravity(),
            frozen=c.survey(),
            earlier=c.orbits.arrivals(),
            j0348=c.orbits.j0348(),
            j1738=c.orbits.j1738(),
        ),
    )


def main(action, *args):
    if action == "evaluate":
        evidence("binary", evaluate(*args[:2], int(args[2])))
    elif action == "score":
        packets, hashes = parents("grsr-binary")
        evidence("timing", dict(combine(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
