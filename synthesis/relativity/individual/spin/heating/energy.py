"""Full mode readback of fixed stellar states, with a separate thermal balance."""

from fractions import Fraction as F
import io
import json
from pathlib import Path
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import profile as previous
from .. import modes as m
from ..separation import I, U, r, OSTAR, SOLAR, RS

HERE = Path(__file__).parent
PROFILE = HERE.parent / "profile.json"
SOURCES = {
    **m.SOURCE,
    **{
        str(q): sha(q)
        for q in (
            Path(__file__),
            HERE / "protocol.md",
            HERE / "test_energy.py",
            PROFILE,
        )
    },
}
SIGMA = I(F("5.670374419e-8"), F("5.670374420e-8"))
SUN = I(F("1.988e30"), F("1.989e30"))
TEMPS = ((16530, 200), (8700, 500))
GOALS = tuple(previous.GRID["goal"])


def heat(s, lag, eta):
    return s * lag * eta


def cap(mass, temp, rate):
    if min(mass.a, rate.a, temp) <= 0:
        raise ValueError("positive stellar inputs required")
    # rate is in 1e-12 s/s. Scale the kg mass before taking its dyadic
    # reciprocal. Division by a positive integer rounds the endpoints directly.
    numerator = 5 * SIGMA * temp**4 * F(r.P) ** 3 / 10**18
    denominator = r.PI * mass * (SUN / 10**30) * rate
    return numerator / denominator


def phasors(t, key):
    _, periods, weights, _ = r.c.orbits.load(key)
    a, b = I(0), I(0)
    for period, weight in zip(periods, weights, strict=True):
        c, d = m.phasor(t * F(period))
        a += F(weight) * c
        b -= F(weight) * d
    return a, b


def spectrum(slow):
    x, y, a, h = (slow[k] for k in ("m1", "m2", "r1", "r2"))
    u, v = (
        2 * OSTAR * (radius * radius * radius * (RS**3) / (SOLAR * mass)).sqrt()
        for radius, mass in ((a, x), (h, y))
    )
    c, d = phasors(u, "577")
    e, f = phasors(v, "secondary")
    re = (3 + (y * c + x * e) / (x + y)) / 4
    im = (y * d + x * f) / (x + y) / 4
    return re * re + im * im


def sign(margins):
    if any(v.high < 0 for v in margins):
        return False
    if all(v.low >= 0 for v in margins):
        return True
    return None


def assess(G, Fmax, p):
    L, H, C = map(F, (previous.L, previous.H, previous.C))
    high = Fmax * p
    gates = [p * H - L, H - G, high - L]
    passed = dict(
        shared=sign(gates),
        overlap=sign([*gates, high - G]),
        central=sign([*gates, C - G, high - C]),
    )
    return dict(
        G=float(G.low),
        power=float(p.low),
        gap=float((G - high).low),
        passes=passed,
        power96=[p.a, p.b],
        fast96=[high.a, high.b],
    )


def evaluate(state):
    slow, fast = (r.enclose(state, s, F(0)) for s in (0.0, 1.0))
    G, Fmax = -slow["reference"], -fast["reference"]
    raw = spectrum(slow)
    full = r.c.survey_point(
        r.P, state[:2], state[2:4], 1.0, 0.25, "spectrum", r.c.orbits.ECLIPSE
    )
    if not float(raw.low) - 1e-12 <= full["power"] <= float(raw.high) + 1e-12:
        raise ArithmeticError("complex power")
    result = {
        name: assess(G, Fmax, p)
        for name, p in (("single", slow["power"]), ("modes", raw))
    }
    result["state"] = state
    result["feedback"] = float((1 - G / Fmax).low)
    return result


def clocks(test):
    q = test["modes"]
    low = max(q["G"], previous.L)
    top = min(q["G"] - q["gap"], previous.H)
    target = previous.C if q["passes"]["central"] else (low + top) / 2
    spins = [(1 - q["G"] * z / target) / test["feedback"] for z in (1.0, q["power"])]
    if not all(0 <= s <= 1 for s in spins):
        raise ArithmeticError("separate spins")
    state = test["state"]
    for s, k in zip(spins, ("reference", "rate")):
        direct = r.c.survey_point(
            r.P, state[:2], state[2:4], s, 0.25, "spectrum", r.c.orbits.ECLIPSE
        )
        if abs(direct[k] + target) > 1.0e-9:
            raise ArithmeticError("equal-rate check")
    times = r.clocks(-target)
    if not (
        times["eight"]["joint_square"] < times["eight"]["threshold"]
        and times["eleven"]["joint_square"] > times["eleven"]["threshold"]
    ):
        raise ArithmeticError("arrival controls")
    lag = {
        str(z): float(cap(I(F(state[1])), 8700 + 500 * z, I(F(target))).high) / spins[1]
        for z in (-2, -1, 0, 1, 2)
    }
    return dict(
        rate=-target,
        spins=spins,
        lag_upper=lag,
        arrivals={k: t["joint_square"] for k, t in times.items()},
    )


def run():
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_energy")
    tests = unittest.TextTestRunner(stream=buf).run(suite)
    if not tests.wasSuccessful():
        raise ValueError(buf.getvalue())
    rows, ids = collect(
        "j0651-spin-profile", previous.GRID, lambda q: q["sources"] == previous.SOURCES
    )
    if ids != json.loads(PROFILE.read_bytes())["inputs"]:
        raise ArithmeticError("wrong parent set")
    details = {}
    counts = {goal: {"pass": 0, "lost": 0, "uncertain": 0} for goal in GOALS}
    for key, packet in rows.items():
        row = packet["row"]
        example = row["example"]
        test = evaluate(example["physical"]["state"])
        goal = key[3]
        if test["single"]["passes"][goal] is not True:
            raise ArithmeticError("original gate changed")
        match = test["modes"]["passes"][goal]
        counts[goal][{True: "pass", False: "lost", None: "uncertain"}[match]] += 1
        if test["modes"]["passes"]["overlap"]:
            test["equal"] = clocks(test)
        test.update(delta=example["delta"], converged=row["solver_success"])
        details["/".join(map(str, key))] = test
    budgets = {}
    for name, box in (("brown", r.c.BROWN), ("original", r.c.BROAD)):
        budgets[name] = {}
        for j, (temp, sd) in enumerate(TEMPS):
            mass, err = map(lambda z: F(str(z)), box[j])
            budgets[name][str(j + 1)] = {}
            for n in (0, 1, 2):
                rate = I(F(previous.L), F(previous.H)) if n else I(F(previous.C))
                M = I(mass - n * err, mass + n * err)
                budgets[name][str(j + 1)][str(n)] = [
                    float(cap(M, temp - n * sd, rate).low),
                    float(cap(M, temp + n * sd, rate).high),
                ]
    return dict(
        inputs=ids,
        sources=SOURCES,
        tests=tests.testsRun,
        budgets=budgets,
        counts=counts,
        details=details,
    )


if __name__ == "__main__":
    evidence("summary", run())
    verdict("diagnostic")
