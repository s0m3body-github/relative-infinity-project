"""Minimize optical residuals subject to spin feasibility, never a new blind score."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import minimize
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import brown as r
from ..photometry import fits
from ..photometry.common import DATA, model
from . import gap

HERE = Path(__file__).parent
BOUND = json.loads((HERE / "bound.json").read_bytes())
C = BOUND["target"]
L, H = [-x for x in reversed(r.band())]
GRID = dict(
    setting=fits.GRID["setting"],
    radius=fits.GRID["radius"],
    shape=list(fits.SHAPES),
    goal=["shared", "overlap", "central"],
    initial=["optical", "interval"],
)
SOURCES = dict(
    model=gap.SOURCE,
    optics=fits.INPUTS,
    profile={
        k: sha(HERE / k)
        for k in (
            "calibrations.jsonl",
            "bound.json",
            "light.json",
            "profile.md",
            "test_profile.py",
            "profile.py",
        )
    },
)


def timing(G, p, f, goal, lo=L, hi=H, centre=C):
    U = p * G / (1 - f)
    scores = [p * hi - lo, hi - G, U - lo]
    if goal == "overlap":
        scores += [U - G]
    elif goal == "central":
        scores += [centre - G, U - centre]
    elif goal != "shared":
        raise ValueError(goal)
    return scores


def certificate(state, goal):
    # Point enclosures for the archived physical state, conditional on its binary64 inputs.
    slow, fast = (r.enclose(state, s, F(0)) for s in (0.0, 1.0))
    for cal in (r.BOX, r.c.BROAD):
        for key, (v, e) in zip(("m1", "m2", "r1", "r2", "inclination"), cal):
            if not (
                F(str(v)) - 2 * F(str(e))
                <= slow[key].low
                <= slow[key].high
                <= F(str(v)) + 2 * F(str(e))
            ):
                return None
    if not F("606.9") <= slow["k1"].low <= slow["k1"].high <= F("626.9"):
        return None
    G, U, p = -slow["reference"], -fast["rate"], slow["power"]
    margins = [p * F(H) - F(L), F(H) - G, U - F(L)]
    if goal == "overlap":
        margins.append(U - G)
    if goal == "central":
        margins.extend((F(C) - G, U - F(C)))
    if not (
        0 < p.low <= p.high < 1
        and G.high < (-fast["reference"]).low
        and min(m.low for m in margins) > 0
    ):
        return None
    return dict(
        margins=[float(m.low) for m in margins],
        dyadic96={
            k: [a.a, a.b]
            for k, a in dict(G=G, U=U, p=p, k1=slow["k1"], gap=G - U).items()
        },
    )


def calibration(g, setting, radius, shape):
    rows = [
        json.loads(x) for x in (HERE / "calibrations.jsonl").read_text().splitlines()
    ]
    (row,) = [
        x for x in rows if x["parameters"] == dict(setting=setting, radius=radius)
    ]
    data = g.Photometry(
        DATA,
        aperture=radius,
        ensemble=setting == "ensemble",
        use_sequence=setting == "sequence",
        quality=setting != "inclusive",
    )
    data.sd = data.initial_sd * np.asarray(row["scales"])[data.block]
    archived = json.loads((HERE / "light.json").read_bytes())["contrasts"][
        f"{setting}/{radius}/{shape}"
    ]
    best = row["shapes"][shape]
    if (
        data.use.sum() != row["n"]
        or archived["free"] != best["chi2"]
        or archived["k2"] != best["k2"]
    ):
        raise ArithmeticError("control sample")
    return data, best


def search(g, setting, radius, shape, goal, initial):
    data, best = calibration(g, setting, radius, shape)
    params = fits.variant(setting, shape)
    centre = np.r_[g.START, 331.1]
    scale = np.r_[g.SCALE, 30.0]
    lo, hi = (np.r_[g.LO, 220.0] - centre) / scale, (
        np.r_[g.HI, 500.0] - centre
    ) / scale

    def residual(x):
        z = centre + x * scale
        return np.r_[
            data.evaluate(z[:10], z[10], params)[0],
            (z[9] - data.rv_centre) / data.rv_sd,
        ]

    def cost(x):
        a = residual(x)
        return float(a @ a)

    def state(x):
        z = centre + x * scale
        return r.b.geometry(z[9], z[10], *z[:3])

    def constraints(x):
        point = state(x)
        y = np.array([point])
        ref, p, f, k = r.vector(y, "577")
        v, e = np.asarray(r.BOX).T
        u = (np.array(point) - v) / (2 * e)
        # Brown cuts are nested inside the earlier mass and K1 intervals.
        return (
            np.r_[
                1 - u,
                1 + u,
                (626.9 - k) / 10,
                (k - 606.9) / 10,
                timing(-ref[0], p[0], f[0], goal),
            ]
            - 5.0e-6
        )

    optical = np.r_[best["theta"], best["k2"]]
    baseline = cost((optical - centre) / scale)
    if abs(baseline - best["chi2"]) > 1.0e-5:
        raise ArithmeticError((baseline, best["chi2"]))
    start = optical.copy()
    if initial == "interval":
        item = BOUND["winner"]["pair"][1]
        k1, k2 = item["k1"], item["k2"]
        _, _, a, h, inc = item["state"]
        axis = r.b.geometry(k1, k2, 1.0, 1.0, inc)[2]
        start[:3] = [a / axis, h / axis, inc]
        start[9:] = [k1, k2]
    x0 = np.clip((start - centre) / scale, lo, hi)
    # Retain the best actual feasible candidate including the initial point.
    found = []

    def record(x):
        if min(constraints(x)) >= -1.0e-6:
            found.append((cost(x), x.copy()))

    record(x0)
    opt = minimize(
        cost,
        x0,
        method="SLSQP",
        bounds=list(zip(lo, hi)),
        constraints={"type": "ineq", "fun": constraints},
        callback=record,
        options=dict(maxiter=120, ftol=1.0e-7, eps=1.0e-5),
    )
    record(opt.x)
    result = dict(
        baseline=baseline,
        initial=cost(x0),
        solver_success=bool(opt.success),
        message=str(opt.message),
        iterations=int(opt.nit),
        evaluations=int(opt.nfev),
        last_min=float(min(constraints(opt.x))),
        example=None,
    )
    for value, x in sorted(found, key=lambda z: z[0]):
        pt = state(x)
        check = certificate(pt, goal)
        if check is None:
            continue
        physical = gap.geometry(pt)
        if not physical["optical"] or physical["same_spin_interval"] is None:
            raise ArithmeticError("physical gate")
        U = -physical["delayed"][0]
        if goal != "shared":
            target = C if goal == "central" else (max(L, physical["G"]) + min(U, H)) / 2
            spins = [
                gap.inverse(physical["G"], p, physical["f"], target)
                for p in (1.0, physical["p"])
            ]
            for s, k in zip(spins, ("reference", "rate")):
                if not 0 <= s <= 1 or abs(r.scalar(pt, s, "577")[k] + target) > 1.0e-9:
                    raise ArithmeticError("equal-rate witness")
            physical.update(
                equal_rate=-target, equal_spins=spins, equal_clocks=r.clocks(-target)
            )
        result["example"] = dict(
            theta_k2=(centre + x * scale).tolist(),
            optical=value,
            delta=value - baseline,
            signed_sigma=residual(x).tolist(),
            physical=physical,
            certificate=check,
        )
        break
    return result


def compare():
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_profile")
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise ArithmeticError("timing tests")
    rows, ids = collect("j0651-spin-profile", GRID, lambda q: q["sources"] == SOURCES)
    groups = {}
    for (setting, radius, shape, goal, initial), packet in rows.items():
        row = packet["row"]
        example = row["example"]
        brief = {k: v for k, v in row.items() if k != "example"}
        if example:
            pt = example["physical"]["state"]
            if certificate(pt, goal) != example["certificate"]:
                raise ArithmeticError("certificate changed")
            brief.update(
                delta=example["delta"],
                k2=example["physical"]["k2"],
                d=example["physical"]["d"],
                common=example["physical"]["same_spin_interval"],
                equal_rate=example["physical"].get("equal_rate"),
                equal_spins=example["physical"].get("equal_spins"),
            )
        groups.setdefault(f"{setting}/{radius}/{shape}/{goal}", {})[initial] = brief
    return dict(
        inputs=ids,
        sources=SOURCES,
        groups=groups,
        missing=[
            k for k, g in groups.items() if all("delta" not in v for v in g.values())
        ],
        unresolved=[
            k
            for k, g in groups.items()
            if any(not v["solver_success"] for v in g.values())
        ],
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        par = dict(zip(GRID, sys.argv[1:], strict=True))
        par["radius"] = int(par["radius"])
        evidence(
            "reading", dict(parameters=par, sources=SOURCES, row=search(model(), **par))
        )
    else:
        evidence("summary", compare())
    verdict("diagnostic")
