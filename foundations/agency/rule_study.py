"""Validate the learning and distributed use of one bit on independent copies."""
from itertools import product
from math import atan, log2, sqrt
from pathlib import Path
import numpy as np
from . import rule as r
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-rule"
FILES = [*(D / p for p in ["protocol.md","test_rule.py","rule.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests", "local", "history", "phase", "undo", "retain"] + [
    f"{i}-{j}" for i, j in product(range(5), repeat=2)]
TOL = 1e-11


def history():
    # Alternate follow/counter instructions after each decision. Compare every path.
    worst = 0.
    learn = [r.action(r.evolve(.75, .5, c)) for c in (0, 1)]
    classical = [[sum((c ^ (a & b)) == z for a, b in product(range(2), repeat=2))/4
                  for z in (0, 1)] for c in (0, 1)]
    for initial in (0, 1):
        for path in product((0, 1), repeat=12):
            c, u, v = initial, 1., 1.
            for j, action in enumerate(path):
                u *= learn[c][action]
                v *= classical[c][action]
                c = action ^ (j % 2)
            worst = max(worst, abs(u-v))
    info = 1 + sum(p*log2(p) for p in classical[0])
    return dict(paths=8192, maximum=float(worst), bits=info,
                flags=["history"] if worst>TOL or abs(info-.1887218755)>1e-10 else [])


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_rule")
    if part == "history":
        return history()
    if part == "local":
        return r.local()
    mode = part if "-" not in part else "loss"
    p, q = (float(i)/4 for i in part.split("-")) if mode == "loss" else (.5, 0.)
    v = 2*sqrt(p*(1-p))*(1-q)
    expected = v*({"phase":1j, "retain":0}.get(mode, 1.))
    target = .5+(1+expected.real)/(4*sqrt(2))
    calibrated = .5+sqrt(1+v*v)/4
    trials = []
    deviations = []
    for c in (0, 1):
        rho = r.evolve(p, q, c, mode)
        t = r.records(rho)
        flip = np.arange(8)^1
        trial = dict(rule=c, F=r.fidelity(rho, p), memory=float(r.memory(rho)[c]),
                     action=float(r.action(rho)[c]), W=r.win(t, c),
                     lost=r.win(r.records(r.replace(rho)), c),
                     wrong=r.win(r.records(rho[np.ix_(flip, flip)]), c),
                     fringe=[float(r.fringe(rho).real), float(r.fringe(rho).imag)],
                     probabilities=t.tolist())
        deviations.extend([abs(np.trace(rho)-1), max(0., -np.linalg.eigvalsh(rho).min()),
                           np.max(abs(rho-rho.T.conj())), np.max(abs(t.sum(axis=(2,3,4))-1)),
                           np.max(abs(np.diff(t.sum(axis=(3,4)), axis=1))),
                           np.max(abs(np.diff(t.sum(axis=2), axis=0))),
                           max(0., -t.min()), abs(r.fringe(rho)-expected),
                           abs(trial["F"]-(p*p+(1-p)**2+sqrt(p*(1-p))*expected.real)),
                           abs(trial["memory"]-1), abs(trial["action"]-.75),
                           abs(trial["W"]-target), abs(trial["wrong"]+target-1),
                           abs(trial["lost"]-.5)])
        if mode == "loss":
            trial["tilt"] = atan(v)
            trial["calibrated"] = r.win(r.records(rho, trial["tilt"]), c)
            deviations.append(abs(trial["calibrated"]-calibrated))
        trials.append(trial)
    deviations.append(np.max(abs(np.array(trials[0]["probabilities"]).sum(axis=(3,4)) -
                                 np.array(trials[1]["probabilities"]).sum(axis=(3,4)))))
    err = float(max(deviations))
    return dict(p=p, q=q, mode=mode, trials=trials, maximum=err,
                flags=[] if np.isfinite(err) and err<TOL else ["channel"])


def review(rows):
    if set(rows) != set(PARTS) or rows["local"]["best"] != .75 or rows["local"]["message"] != 1.:
        raise ValueError("Missing or invalid strategy control")
    checks = [v for v in rows.values() if "trials" in v]
    if any([w["rule"] for w in z["trials"]] != [0,1] for z in checks):
        raise ValueError("Rule omission")
    return dict(tests=rows["tests"]["tests"], maximum=max(v["maximum"] for v in checks),
                fixed_below_classical=[k for k in PARTS if "-" in k and rows[k]["trials"][0]["W"]<.75],
                six={k:[rows[k]["trials"][0][v] for v in ("memory","action","F","W")]
                     for k in ("2-0","2-2","2-4","3-0","3-2","3-4")}, flags=[])


if __name__ == "__main__":
    run(NAME, PARTS, FILES, evaluate, review)
