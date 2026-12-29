"""Physical gates and external versus local time controls."""
from itertools import product
from math import sqrt, isfinite
from pathlib import Path
from . import branch_clock as t
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-time"
FILES = [*(D / p for p in ["protocol.md","loop-protocol.md","time-protocol.md","branch_clock.py","rule.py","test_time.py"]),
         f"rip_queue/studies/{NAME}.json", f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]

PARTS = ["tests"]+[f"{law}-{d}" for law in t.LAWS for d in (1,2,4,8,16)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_time")
    law,dist = part.split("-")
    d = int(dist)
    data,errors = {},[]
    for s,m,early,route in product((.25,1,4,16), (1,2,4,8), (False,True), t.ROUTES):
        run_rows = [t.trial(d,s,m,law,c,g,early,route) for c,g in product((0,1), repeat=2)]
        l = 4*d+4+2*(route=="extra")
        n = {"external":l*s/8, "update":l/8, "use":int(route!="bypass"),
             "contact":{"active":1, "bypass":0, "extra":3}[route], "clean":0}[law]
        v = (15/16)**(m*n) if early else 1.
        for r in run_rows:
            errors.extend([abs(r["F"]-(1+v)/2), abs(r["game"]-(.5+(1+v)/(4*sqrt(2)))),
                           abs(r["steps"]-m*(l+2)), abs(r["exposed"]-m*l),
                           abs(r["time"]-s*(m*(l+2)+3)), max(0.,r["full"]-r["F"])])
        mean = sum(r["correct"] for r in run_rows)/4
        errors.append(abs(mean-(.5 if route=="bypass" else 1.)))
        data[f"{s}-{m}-{int(early)}-{route}"] = [
            run_rows[0]["F"], run_rows[0]["game"], mean, run_rows[0]["markers"],
            min(z["full"] for z in run_rows), max(z["full"] for z in run_rows)]
    peak = max(errors)
    return dict(responses=data, maximum=peak, runs=len(data)*4,
                flags=[] if isfinite(peak) and peak<1e-11 else ["rate or return"])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Coverage")
    trials = [rows[p] for p in PARTS[1:]]
    contrasts = {}
    for d, key in ((1,"1-1-1-active"),(1,"4-1-1-active"),(4,"1-1-1-active"),
                   (4,"4-1-1-active"),(1,"1-1-1-extra"),(1,"1-1-1-bypass"),
                   (1,"1-1-0-active")):
        contrasts[f"{d}-{key}"] = {law:rows[f"{law}-{d}"]["responses"][key][0] for law in t.LAWS}
    return dict(tests=rows["tests"]["tests"], runs=sum(v["runs"] for v in trials),
                maximum=max(v["maximum"] for v in trials), contrasts=contrasts, flags=[])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
