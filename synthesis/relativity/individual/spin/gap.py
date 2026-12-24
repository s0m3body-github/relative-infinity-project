"""Can two timing ranges touch at known velocities, with unknown spin work?"""

from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.stats import qmc
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import brown as r

HERE = Path(__file__).parent
SEEDS = [str(n) for n in range(221240, 221252)]
GRID = dict(part=["archive", "checks", *SEEDS])
SOURCE = {
    **r.SOURCES,
    **{
        p.name: sha(p)
        for p in (
            Path(__file__),
            HERE / "test_gap.py",
            HERE / "protocol.md",
            r.HERE / "brown.json",
            *(r.b.RESULTS / (case + "-draws.csv") for case in r.b.GEMINI),
        )
    },
}
RADII = (0.0123, 0.0161)
TARGET = -json.loads((r.HERE / "brown.json").read_bytes())["original"]["observed"]


def distance(G, p, f):
    return G * (1 - p / (1 - f))


def inverse(G, p, f, U):
    return (1 - G * p / U) / f


def geometry(state):
    ref, p, f, k = r.vector(np.array([state]), "577")
    G, p, f, k1 = map(float, (-ref[0], p[0], f[0], k[0]))
    gap = distance(G, p, f)
    delayed = r.scalar(state, 1, "577")["rate"]
    if abs(G + delayed - gap) > 1.0e-10:
        raise ArithmeticError("rate distance")
    same = r.detail(state, 1.0, "577")
    clocks = {
        k: r.clocks(v) for k, v in (("slow_prompt", -G), ("fast_delayed", delayed))
    }
    if any(t["eleven"]["joint_square"] <= r.EC.THRESHOLD[11] for t in clocks.values()):
        raise ArithmeticError("journal control")
    alts = {}
    for family in r.b.MATERIAL:
        power = r.scalar(state, 0, family)["power"]
        alts[family] = distance(G, power, f)
    spectrum = r.c.survey_point(
        r.P, state[:2], state[2:4], 0, 0.25, "spectrum", r.c.orbits.ECLIPSE
    )
    alts["spectrum"] = distance(G, spectrum["power"], f)
    return dict(
        state=state,
        k1=k1,
        k2=k1 * state[0] / state[1],
        G=G,
        p=p,
        f=f,
        d=gap,
        other_gaps=alts,
        same_spin_interval=same["spin_intersection"],
        optical=same["optical"],
        prompt=[-G / (1 - f), -G],
        delayed=[delayed, -G * p],
        clocks=clocks,
        central_spins=[inverse(G, c, f, TARGET) for c in (1.0, p)],
    )


def archive():
    named = {
        k: geometry(v["at_zero"]["state"]) for k, v in r.geometry()["fits"].items()
    }
    summaries = {}
    for case in r.b.GEMINI:
        items = r.b.optical(case)
        for tag in ("optical_K2", "fixed_331.1"):
            states = [state for name, state in items if name.startswith(tag + "/")]
            if len(states) != 200:
                raise ValueError(f"{case} {tag} has {len(states)} rows")
            x = np.asarray(states)
            ref, p, f, k = r.vector(x, "577")
            allowed = r.gates(x, k) >= 0
            d = distance(-ref, p, f)
            l, h = r.spin_window(ref, p, f, *r.band())
            summaries[case + "/" + tag] = dict(
                total=len(x),
                optical=int(allowed.sum()),
                overlap=int((d <= 0).sum()),
                optical_overlap=int((allowed & (d <= 0)).sum()),
                optical_shared_survey=int((allowed & (l <= h)).sum()),
                quantiles=np.quantile(d, [0, 0.025, 0.5, 0.975, 1]).tolist(),
                signed=d.tolist(),
            )
    return dict(fits=named, draws=summaries)


def scan(seed):
    means, sd = np.asarray(r.BOX).T[:, [0, 1, 2, 4]]
    u = qmc.Sobol(4, scramble=True, seed=int(seed)).random_base2(14)
    base = means + sd * (4 * u - 2)
    lo, hi = r.band()
    states, ends, ls, hs = [], [], [], []
    accept = np.ones(len(base), bool)
    for radius in RADII:
        rows = np.insert(base, 3, radius, axis=1)
        ref, p, f, k1 = r.vector(rows, "577")
        accept &= r.gates(rows, k1) > 0
        l, h = r.spin_window(ref, p, f, lo, hi)
        states.append(rows)
        ends.append(-ref * p / (1 - f))
        ls.append(l)
        hs.append(h)
    left, right = np.maximum(*ls), np.minimum(*hs)
    common = accept & (left < right)
    G = -ref
    score = np.minimum.reduce([G - ends[0], TARGET - G, ends[1] - TARGET])
    ok = common & (score > 0)
    result = dict(
        total=len(base),
        optical=int(accept.sum()),
        common=int(common.sum()),
        pairs=int(ok.sum()),
        best=None,
    )
    if np.any(ok):
        j = int(np.argmax(np.where(ok, score, -np.inf)))
        result["best"] = dict(
            seed=seed,
            index=j,
            margin=float(score[j]),
            states=[z[j].tolist() for z in states],
            spin=float((left[j] + right[j]) / 2),
        )
    return result


def enclose(states, spin):
    # Enclose the two endpoint magnitudes and both rates at a common interior spin.
    # Brown's routine pads positive s, safely enclosing the exact s=1 endpoint too.
    if states[0][:3] + states[0][4:] != states[1][:3] + states[1][4:]:
        raise ArithmeticError("shared geometry")
    if tuple(x[3] for x in states) != RADII:
        raise ArithmeticError("secondary radii")
    for n in (100, 500, 1000, 5000, 10000, 50000, 100000, 1000000):
        valid = True
        margins = []
        bounds = []
        for j, state in enumerate(states):
            slow, fast, both = [r.enclose(state, s, F(1, n)) for s in (0.0, 1.0, spin)]
            G, U = -slow["reference"], -fast["rate"]
            margins.append(G - U if not j else U - F(TARGET))
            margins.append(F(TARGET) - G)

            def inside(k, a, b):
                return a <= both[k].low <= both[k].high <= b

            valid &= all(
                inside(key, F(str(v)) - 2 * F(str(e)), F(str(v)) + 2 * F(str(e)))
                for cal in (r.BOX, r.c.BROAD)
                for key, (v, e) in zip(("m1", "m2", "r1", "r2", "inclination"), cal)
            )
            valid &= (
                inside("spin", 0, 1)
                and inside("k1", F("606.9"), F("626.9"))
                and inside("k1", F("588.8"), F("644.4"))
            )
            valid &= all(
                inside(key, *map(F, r.band())) for key in ("reference", "rate")
            )
            z = dict(**both, G=G, U=U, gap=G - U)
            bounds.append({key: [a.a, a.b] for key, a in z.items()})
        if valid and all(d.low > 0 for d in margins):
            return dict(
                step=str(F(1, n)),
                dyadic96=bounds,
                lower_margins=[float(x.low) for x in margins],
            )
    raise ArithmeticError("interval comparison")


def certify(win):
    pair = list(map(geometry, win["states"]))
    if pair[0]["k1"] != pair[1]["k1"] or pair[0]["k2"] != pair[1]["k2"]:
        raise ArithmeticError("speed mismatch")
    exact = []
    for state, entry in zip(win["states"], pair):
        common = r.detail(state, win["spin"], "577")
        if not common["both"] or not common["optical"]:
            raise ArithmeticError("shared fit")
        entry["common"] = common
    for law, spin in zip(("reference", "rate"), pair[1]["central_spins"]):
        d = r.scalar(pair[1]["state"], spin, "577")
        if not (0 < spin < 1 and abs(d[law] + TARGET) < 1e-10):
            raise ArithmeticError("central overlap")
        exact.append(d[law])
    return dict(
        **win,
        pair=pair,
        central=exact,
        clocks=r.clocks(-TARGET),
        certificate=enclose(win["states"], win["spin"]),
    )


def checks():
    log = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [
            __package__ + ".test_gap",
            "synthesis.relativity.individual.test_brown",
            "synthesis.relativity.individual.test_brown_merge",
            "simulator.test_j0651_scale",
            "simulator.test_binary_structure",
        ]
    )
    result = unittest.TextTestRunner(stream=log).run(suite)
    if not result.wasSuccessful():
        raise ArithmeticError(log.getvalue())
    return dict(tests=result.testsRun)


def join():
    rows, ids = collect("j0651-spin-trial", GRID, lambda q: q["sources"] == SOURCE)
    scans = [rows[k,]["row"] for k in SEEDS]
    counts = {
        k: sum(z[k] for z in scans) for k in ("total", "optical", "common", "pairs")
    }
    best = max(
        (z["best"] for z in scans if z["best"]), key=lambda z: z["margin"], default=None
    )
    return dict(
        inputs=ids,
        sources=SOURCE,
        archive=rows["archive",]["row"],
        checks=rows["checks",]["row"],
        counts=counts,
        winner=certify(best) if best else None,
        target=TARGET,
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        part = sys.argv[1]
        row = (
            archive()
            if part == "archive"
            else checks() if part == "checks" else scan(part)
        )
        evidence("reading", dict(parameters=dict(part=part), sources=SOURCE, row=row))
    else:
        evidence("summary", join())
    verdict("diagnostic")
