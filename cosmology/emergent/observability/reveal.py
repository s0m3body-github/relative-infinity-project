"""Score public forecasts after release of the original key packets."""
import json
import math
import sys
import unittest
from functools import lru_cache
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from . import stream, intervention

AREA = stream.AREA
RECIPE = "observability-reveal-run"
LIMITS = np.array([2e-6, 4e-6])
FILES = ("draws.json", "blind-predictions.json", "public_blind_push.json", "inference-forecast.md",
         "reveal.py", "test_reveal.py", "intervention.py", "stream.py", "inference.py")


def copies(p, sign):
    c = complex(p, sign*math.sqrt(p*(1-p)))
    return c, (1+1j*(1-2*c))/2


def integrate(c, lam, n):
    z, _ = stream.prepare(0, 0, n, 32)
    x = np.arange(-32*n, 32*n)/n
    z[:, 2:] = c*z[:, :2]
    z[:, :2] *= 1-c
    mass = 1-.07*np.tanh(x/1.5)
    stream.evolve(z, mass, n, n, 0, lam)
    X, rate, charge, tap = stream.observe(z, x, n, lam)
    if abs(charge-3.4) > 1e-8 or tap < 1e-6:
        raise ArithmeticError("charge or tap")
    return np.array([X, rate])


@lru_cache(None)
def baseline(n):
    return integrate(0j, 0., n)


def decide(residual, uncertainty, tol):
    if abs(residual)+uncertainty <= tol:
        return "pass"
    return "miss" if abs(residual)-uncertainty > tol else "open"


def converging(first, last):
    return bool(last < first or max(first, last) < 1e-10)


def run(j):
    keys = json.loads((AREA/"draws.json").read_text())
    rec = json.loads((AREA/"blind-predictions.json").read_text())["trials"][j]
    states, laws = keys["states"], keys["laws"]
    i = states["order"][j]
    p, sign = states["states"][i]
    c, remix = copies(p, sign)
    lam = laws["laws"][i]
    J, Z = intervention.exact(states, laws, j)
    obs = keys["sensor"][j]
    noise = np.max(abs(Z-np.array(obs["Z"])))
    meter = obs["J"]/J-1
    slopes = (4*Z[0]-Z[1])*512
    theory = 2j*lam*J*p*c
    bias = float(np.max(abs(slopes-[theory.real, theory.imag])))
    tags = ["empty", "no coupling", "weak"]
    flags = []
    ordinary = i < 12
    if noise > 1e-9 or abs(meter) > .0005 or bias > 2e-5:
        flags.append("instrument or slope allowance")
    if rec["abstain"] == ordinary:
        flags.append("abstention")
    row = dict(id=j, kind="ordinary" if ordinary else tags[i-12], p=p, h=c.imag, lam=lam, J=J,
               noise=noise, meter=meter, bias=bias, flags=flags, abstain=rec["abstain"])
    if rec["abstain"] or not ordinary:
        return row
    if sign*rec["h"] <= 0:
        flags.append("branch")
    for name, val, tol, width in (("p", p, .003, .012), ("lam", lam, .005, .025)):
        a, b = rec[name+"_bounds"]
        row[name+"_error"] = rec[name]-val
        row[name+"_width"] = b-a
        if abs(rec[name]-val) > tol or not a <= val <= b or b-a > width:
            flags.append(name)
    grids = [np.array([integrate(q, lam, n)-baseline(n) for q in (c, remix)])
             for n in (256, 512, 1024)]
    y = grids[-1]
    d1, d2 = abs(grids[1]-grids[0]), abs(y-grids[1])
    u = 4*(d2+abs(np.subtract(rec["forecast"], rec["coarse"])))+2e-10
    residual = rec["forecast"]-y
    fixed = rec["fixed"]-y
    row.update(grids=[g.tolist() for g in grids], allowance=u.tolist(), residual=residual.tolist(),
               fixed_residual=fixed.tolist(), null_fails=np.any(abs(y)-u > LIMITS, axis=1).tolist(),
               decision=[], fixed_decision=[])
    for a in range(2):
        for k in range(2):
            status = decide(residual[a, k], u[a, k], LIMITS[k])
            row["decision"].append(status)
            row["fixed_decision"].append(decide(fixed[a, k], u[a, k], LIMITS[k]))
            if status != "pass":
                flags.append(f"arm {a}, column {k} {status}")
            if not converging(d1[a, k], d2[a, k]):
                flags.append(f"arm {a}, column {k} convergence")
    return row


def summarize():
    packets, inputs = parents(RECIPE)
    rows = sorted([r for _, data in packets for r in data["reading.json"]], key=lambda r:r["id"])
    if [r["id"] for r in rows] != list(range(15)):
        raise ValueError("Missing or repeated ID")
    flags = [str(r["id"])+" "+f for r in rows for f in r["flags"]]
    scored = [r for r in rows if "decision" in r]
    null = [sum(r["null_fails"][i] for r in scored) for i in range(2)]
    if min(null) < 9:
        flags.append("zero baseline")
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("reveal", "inference", "stream", "pulse", "vector")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    stats = dict(scored=len(scored), abstained=sum(r["abstain"] for r in rows),
                 null_fails=null, max_bias=max(r["bias"] for r in rows))
    for k in ("decision", "fixed_decision"):
        stats[k] = {s:sum(r[k].count(s) for r in scored) for s in ("pass", "open", "miss")}
    if scored:
        for k in ("p_error", "lam_error", "p_width", "lam_width"):
            stats["max_"+k] = max(abs(r[k]) for r in scored)
        stats["max_with_allowance"] = np.max([np.abs(r["residual"])+r["allowance"] for r in scored], axis=0).tolist()
        stats["max_allowance"] = np.max([r["allowance"] for r in scored], axis=0).tolist()
    evidence("summary", dict(sources={k:sha(AREA/k) for k in FILES}, inputs=inputs, stats=stats,
                            tests=tests.testsRun, flags=flags, rows=rows))
    verdict("gap" if flags else "diagnostic")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        start = int(sys.argv[1][1:])
        rows = [run(i) for i in range(start, 15, 5)]
        evidence("reading", rows)
        verdict("gap" if any(r["flags"] for r in rows) else "diagnostic")
    else:
        summarize()
