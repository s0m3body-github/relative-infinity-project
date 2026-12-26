"""Paired interventions. The intact treatment never sees a replay answer."""
from itertools import product
from math import cos, pi
from pathlib import Path
import numpy as np
from . import loop as m
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-loop"
FILES = [*(D / p for p in ["protocol.md","loop-protocol.md","replacement.md","loop.py","test_loop.py","forecast_replacement.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests", "forecast"] + ["-".join(k) for k in product(
    ("early","late"), m.KINDS, ("live",)+m.METHODS)]
SETTINGS = list(product(range(2), repeat=2))
TOL = 1e-11


def evaluate(part):
    if part in ("tests", "forecast"):
        return tests(__package__+(".test_loop" if part=="tests" else ".forecast_replacement"))
    t, kind, method = part.split("-")
    early = t=="early"
    rows, conditions, errors = {}, {}, []
    for side in (("none",) if method=="live" else ("out","back")):
        used = side != "none" and (kind in ("goal","relay") or
                                  (kind=="oneway" and side=="back"))
        expected = np.array([c ^ (g if kind in ("goal","oneway") else 0)
                             for c,g in SETTINGS])
        def batch(**kwargs):
            return [m.trial(c, g, early, kind=kind, cut=side,
                            method="swap" if method=="live" else method, **kwargs)
                    for c,g in SETTINGS]
        rows[side] = batch()
        z = np.array([v["decision"] for v in rows[side]])
        wire = np.array([v["wire"] for v in rows[side]]).mean(axis=0)
        cond = float(np.mean(abs(z-expected)))
        pooled = float(abs(z.mean()-expected.mean()))
        errors.extend([abs(cond-.5*used), pooled, np.max(abs(wire-.5))])
        probes = {}
        for keep, mark, angle in product((False,True), ("none","keep","undo"), (0., pi/3, pi/2)):
            if (mark=="none") != (angle==0):
                continue
            data = batch(mark=mark, angle=angle, keep=keep)
            f = [v["return"] for v in data]
            probes[f"{int(keep)}-{mark}-{angle:.5f}"] = f
            for (c,g), v in zip(SETTINGS, data, strict=True):
                # D then carries one of two orthogonal donor records. Projecting
                # the entire work back on its original Bell blank costs half.
                blank = .5 if used and keep else 1.
                errors.extend([v["excursion"], abs(v["rule"]-c), abs(v["blank"]-blank)])
                if not keep:
                    errors.append(abs(v["decision"]))
                if method in ("live","swap","mask"):
                    lost = early and keep and used and method=="swap" and kind in ("goal","relay")
                    visibility = 0 if lost else cos(angle) if early and mark=="keep" else 1
                    errors.append(abs(v["return"]-(1+visibility)/2))
        conditions[side] = dict(conditional=cond, pooled=pooled, levels=wire.tolist(),
                                returns=probes)
    peak = float(max(errors))
    return dict(raw=rows, controls=conditions, maximum=peak,
                flags=[] if np.isfinite(peak) and peak<TOL else ["control"])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete paired study")
    compact = {}
    for key in PARTS[2:]:
        data = rows[key]
        compact[key] = {side: [r["conditional"], r["pooled"],
                                   min(z["return"] for z in data["raw"][side])]
                        for side, r in data["controls"].items()}
    return dict(tests=rows["tests"]["tests"], proposed=rows["forecast"]["tests"],
                comparison=compact, maximum=max(rows[k]["maximum"] for k in PARTS[2:]),
                flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
