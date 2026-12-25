"""Re-examine earlier failures without changing the prior criteria or cases."""
import math
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import inference, intervention, receiver, stream, vector

AREA = stream.AREA
RECIPE = "observability-robustness-run"
NAMES = ("y", "left", "right", "window")


def bounds(a0, a1, y0, y1, j0, j1):
    if min(a0, y0, j0) <= 0:
        raise ValueError("Degenerate response")
    def strength(a, y, j):
        return (a*a+y*y)**2/(2*j*y**3)
    p = [y0*y0/(a1*a1+y0*y0), y1*y1/(a0*a0+y1*y1)]
    y = min(y1, max(y0, math.sqrt(3)*a0))
    lam = [strength(a0, y, j1), max(strength(a1, u, j0) for u in (y0, y1))]
    return p, lam


def adversary(row, J, slope, eps):
    x, y = slope
    a = abs(x)
    w = 5*eps/inference.T
    if min(a, y) <= 2*w+2e-5 or x*row["h"] >= 0:
        return dict(stable=False, passed=False)
    pp, ll = bounds(a-w, a+w, y-w, y+w, J*(1-inference.REL), J*(1+inference.REL))
    dp = max(abs(v-row["p"]) for v in pp)
    dl = max(abs(v-row["lam"]) for v in ll)
    return dict(stable=True, passed=bool(dp <= .003 and dl <= .005),
                p=pp, lam=ll, dp=dp, dl=dl)


def audit():
    keys = json.loads((AREA/"draws.json").read_text())
    rows = json.loads((AREA/"reveal_results.json").read_text())["rows"]
    results = []
    for row in rows:
        if row["kind"] != "ordinary":
            continue
        J, Z = intervention.exact(keys["states"], keys["laws"], row["id"])
        slope = (4*Z[0]-Z[1])/inference.T
        def test(eps):
            return adversary(row, J, slope, eps)
        lo, hi = 0., 1e-4
        if not test(lo)["passed"] or test(hi)["passed"]:
            raise ArithmeticError("No crossing in bracket")
        for _ in range(50):
            mid = (lo+hi)/2
            if test(mid)["passed"]:
                lo = mid
            else:
                hi = mid
        results.append(dict(id=row["id"], fine=test(1e-9), old=test(1e-6), lo=lo, hi=hi))
    stats = dict(limit=min(results, key=lambda a:a["lo"])["id"],
                 lo=min(r["lo"] for r in results), hi=min(r["hi"] for r in results))
    for k in ("fine", "old"):
        stable = [r[k] for r in results if r[k]["stable"]]
        stats[k] = dict(stable=len(stable), passed=sum(r["passed"] for r in stable),
                        dp=max((r["dp"] for r in stable), default=None),
                        dl=max((r["dl"] for r in stable), default=None))
    return dict(stats=stats, trials=results)


def weights(x, n):
    # The grid starts at -box. For each Fourier mode integrate over [-1/4,1/4].
    freq = np.fft.fftfreq(len(x), 1/n)
    return np.roll(np.fft.ifft(.5*np.sinc(.5*freq)).real, len(x)//2)


def read(z, dz, w, n, mask):
    centre = len(mask)//2
    pts = [centre, centre-n//2, centre+n//2]
    def tap(v):
        u = v.sum(axis=(0, 1))
        return np.append(u[pts], np.sum(mask*u))
    t = tap(z)
    return -(tap(dz)/t).imag/w, abs(t)


def solve(case, side, n, sub, box):
    steps = n*sub
    dt = 1/steps
    history = []
    drift, gate = 0., 1.
    for j in range(9):
        x, start, m, w = receiver.prepare(case, j, side, n, box)
        z = np.ascontiguousarray(start.reshape(len(x), 2, 2).transpose(2, 1, 0))
        mask = weights(x, n)
        freq = 2*np.pi*np.fft.fftfreq(len(x), 1/n)
        rows = []
        def rhs(v):
            return vector.rhs(v, freq, m, 1/3)
        for i in range(steps+1):
            a = rhs(z)
            if i % (steps//64) == 0:
                rate, tap = read(z, a, w, n, mask)
                if i == 0:
                    ref = tap
                drift = max(drift, float(abs(np.sum(abs(z)**2)/n-4*receiver.CASES[case][0])))
                gate = min(gate, float(np.min(tap/ref)))
                rows.append(rate)
            if i == steps:
                break
            b = rhs(z+.5*dt*a)
            c = rhs(z+.5*dt*b)
            d = rhs(z+dt*c)
            z += dt/6*(a+2*(b+c)+d)
        history.append(rows)
    data = np.array(history)
    if not np.isfinite(data).all():
        raise ValueError("lost signal")
    return data-data[:1], drift, gate


def compare(case, side, prior):
    grids = [(32, 2, 32), (64, 2, 32), (128, 2, 32), (64, 4, 32), (64, 2, 48)]
    data = [solve(case, side, *args) for args in grids]
    drift, gate = max(v[1] for v in data), min(v[2] for v in data)
    rates, flags = {}, []
    for i, name in enumerate(NAMES):
        a, b, c, dt, box = [v[0][:, :, i] for v in data]
        old = prior[name]
        span = np.ptp(c, axis=0)
        changes = [float(np.max(abs(h-l))) for h, l in ((a,b), (b,c), (dt,b), (box,b))]
        old_diff = max(float(np.max(abs(c[:, -1]-old["final"]))), float(abs(max(span)-old["maximum"])))
        tol = 4*max(*changes[1:], old_diff)+2e-12
        lower = stream.labels(c, 1e-4+tol)
        upper = stream.labels(c, 1e-4-tol) if tol < 1e-4 else 9
        valid = gate >= .1 and drift <= 1e-8 and (changes[1] < changes[0] or max(changes[:2]) <= 2e-12)
        labels = lower if valid and lower == upper else None
        if labels is None:
            flags.append(name)
        rates[name] = dict(labels=labels, lower=lower, upper=upper, prior=old["labels"],
                           drift=drift, gate=gate, changes=changes, disagreement=old_diff,
                           allowance=tol, maximum=float(max(span)), history=c.tolist())
    return dict(rates=rates, flags=flags)


def summarize():
    items, inputs = parents(RECIPE)
    rows = {p["part"]:files["reading.json"] for p, files in items}
    noise = rows.pop("precision")
    if set(rows) != set(receiver.CASES):
        raise ValueError("Incomplete receiver cases")
    labels, flags = {}, []
    for name, sides in rows.items():
        for side, panel in sides.items():
            key = name+"_"+side
            flags.extend(key+" "+f for f in panel["flags"])
            labels[key] = [panel["rates"][k]["labels"] for k in NAMES]
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("robustness", "receiver", "inference", "reveal")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    sources = {f:sha(AREA/f) for f in ("robustness.py", "robustness.md", "test_robustness.py",
               "receiver_results.json", "reveal_results.json", "draws.json", "intervention.py",
               "inference.py", "receiver.py", "stream.py", "vector.py")}
    evidence("summary", dict(sources=sources, inputs=inputs, flags=flags, labels=labels, names=NAMES,
                             tests=tests.testsRun, noise=noise, panels=rows))
    verdict("gap" if flags else "diagnostic")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        key = sys.argv[1]
        if key == "precision":
            result = audit()
            flags = []
        else:
            prior = json.loads((AREA/"receiver_results.json").read_text())["panels"]
            result = {k:compare(key, side, prior[key+"_"+k]) for k, side in (("p", 1), ("m", -1))}
            flags = [f for row in result.values() for f in row["flags"]]
        evidence("reading", result)
        verdict("gap" if flags else "diagnostic")
    else:
        summarize()
