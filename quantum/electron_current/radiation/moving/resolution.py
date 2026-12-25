"""Resolve the weak binding rows and perturb both masses without re-fitting."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from . import bound as b
from rip_queue.data import sha
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = b.FILES+[HERE/n for n in ("bound.py","emitter-bound.json","test-bound-issued.txt",
                                   "resolution-protocol.md","resolution-push.json")]
ARCHIVE = json.loads((HERE/"emitter-bound.json").read_bytes())


def check_archive():
    for path, digest in ARCHIVE["sources"].items():
        old = HERE/"test-bound-issued.txt" if path.endswith("/test_bound.py") else Path(path)
        if sha(old)!=digest:
            raise ValueError(f"source mismatch {path}")


def perturb(row):
    m,h,c,n = (row[k] for k in ("m","h","c","count"))
    # Independent finite perturbation of both bands, with the original spectator grid.
    k = (np.arange(n)+.5-n/2)*(2*np.pi/n)
    step = 1.e-5
    def square(t):
        z = np.sin(t/2)
        return (2*z*(1+c*z*z)/h)**2
    spectator = square(k)
    checks = []
    for key in b.LAWS:
        signals = []
        for state in row[key]["states"]:
            if not state["bound"]:
                continue
            active = square(h*state["p"]-k)
            def root(dm,dn):
                pair = np.sqrt((m+dm)**2+active)+np.sqrt((1-m+dn)**2+spectator)
                lo = state["E"]-2*step
                hi = min(state["E"]+2*step,np.nextafter(float(pair.min()),-np.inf))
                return brentq(lambda e: np.mean(1/(pair-e))-1/state["g"],lo,hi,
                              xtol=2.e-15,rtol=1.e-15)
            response = np.array([root(step,0.)-root(-step,0.),
                                 root(0.,step)-root(0.,-step)])/(2*step)
            if not state["p"]:
                base = response
            else:
                clocks = response/base
                signals.append(dict(p=state["p"],clocks=clocks.tolist(),
                                    error=float(max(abs(clocks-state["clocks"])))))
        checks.append(dict(law=key,rows=signals))
    return checks


def evaluate(part):
    check_archive()
    if part=="tests":
        return tests(__package__+".test_bound")
    old = ARCHIVE["results"][part]
    last = old["levels"][-1]
    levels = [last]
    if old["flags"]:
        if old["flags"]!=["refinement"]:
            raise ValueError(part)
        for n in (131072,262144):
            levels.append(b.trial(last["m"],last["B"],last["h"],last["c"],n))
    diffs = [b.comparison(x,y) for x,y in zip(levels,levels[1:])]
    flags = list(levels[-1]["flags"])
    if diffs and diffs[-1]>1.e-7:
        flags.append("refinement")
    checks = perturb(levels[-1])
    if any(len(z["rows"])!=2 or any(p["error"]>1.e-7 for p in z["rows"]) for z in checks):
        flags.append("perturbation")
    return dict(levels=levels[1:],changes=diffs,checks=checks,flags=flags)


def review(rows):
    check_archive()
    updated = {}
    refined = []
    errors = []
    for key,row in rows.items():
        if key=="tests":
            continue
        old = ARCHIVE["results"][key]
        if row["levels"]:
            updated[key] = dict(levels=[old["levels"][-1],*row["levels"]],diffs=row["changes"])
            refined.append(key)
        else:
            updated[key] = old
        errors.extend(t["error"] for law in row["checks"] for t in law["rows"])
    screen = b.review(updated)
    screen.update(refined=sorted(refined),perturbed=len(errors),discrepancy=max(errors))
    if len(errors)!=240 or len(refined)!=16:
        screen["flags"].append("count")
    return screen


if __name__=="__main__":
    run("emitter-resolution",b.PARTS,FILES,evaluate,review)
