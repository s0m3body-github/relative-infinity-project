"""Reproduce the two sets of findings. The cursor files are optional and kept local."""
from pathlib import Path
import json
import math
import sys
from . import witness, learn, budget, independent, chart

HERE = Path(__file__).parent
HUMAN = HERE.parents[1]/"aspect"/"control"
MODEL = dict(witness=witness, learn=learn, budget=budget)
REPORTS = ("judgment", "disrupt", "lock")
SPLITS = dict(witness=8, learn=16, budget=21, judgment=16, disrupt=15, lock=6, mark=7, old=6)
PARTS = [f"{s}-{i}" for s,n in SPLITS.items() for i in range(n)]


def same(x,y):
    if isinstance(x,dict) and isinstance(y,dict) and x.keys() == y.keys():
        for k in x:
            same(x[k],y[k])
    elif isinstance(x,(list,tuple)) and isinstance(y,(list,tuple)) and len(x)==len(y):
        for a,b in zip(x,y):
            same(a,b)
    elif isinstance(x,float) and isinstance(y,float):
        if not math.isclose(x,y,abs_tol=1e-12,rel_tol=1e-10):
            raise ArithmeticError((x,y))
    elif x != y:
        raise ArithmeticError("different results")


def inputs(s):
    if s == "mark":
        from ..twins import mark
        return HERE.parent/"twins"/"twinmark.json", [str(i) for i in range(49)], (
            lambda p: mark.gates(int(p)) if int(p)<16 else mark.scan(int(p)-16))
    if s == "old":
        from ...aspect.sequence.ordering import learn as old
        return HUMAN.parent/"sequence"/"ordering"/"learn.json", old.PARTS, old.trial
    if s in REPORTS:
        from ...aspect.control import judgment, disrupt, lock
        m = dict(judgment=judgment,disrupt=disrupt,lock=lock)[s]
        return HUMAN/(s+".json"), m.PARTS, m.trial
    m = MODEL[s]
    return HERE/(s+".json"), m.PARTS, witness.survey if s == "witness" else m.trial


def replay(job):
    s, i = job.split("-")
    path, parts, run = inputs(s)
    table = json.loads(path.read_text())["results"]
    if set(table)-{"tests"} != set(parts):
        raise ArithmeticError("missing row")
    tested = parts[int(i)::SPLITS[s]]
    for p in tested:
        actual = run(p)
        if s == "learn":
            independent.check_tracking(actual)
        if s == "budget":
            independent.check_costs(actual)
        if s == "mark":
            actual = json.loads(json.dumps(actual))
        same(table[p], actual if s == "mark" else dict(data=actual,flags=[]))
    return dict(name=s,parts=tested)


def review(include_reports=True):
    modules = MODEL.copy()
    if include_reports:
        from ...aspect.control import judgment, disrupt, lock
        modules.update(judgment=judgment,disrupt=disrupt,lock=lock)
    out = {}
    for name,m in modules.items():
        record = json.loads(inputs(name)[0].read_text())
        rows = {p:record["results"][p]["data"] for p in m.PARTS}
        reduced = m.review(rows)
        if name == "witness":
            out["counterexample"] = reduced["scores"].pop("partial_ns")
        if name in MODEL:
            reduced["flags"] = []
        same(record["audit"],reduced)
        if name == "budget":
            if list(record["flags"]) != ["tests"] or "test_trial_budget" not in str(record["flags"]):
                raise ArithmeticError("missing original failure")
            out["chart"] = chart.draw(rows)
        elif name == "judgment":
            same(record["flags"], {"review": ["first screen mismatch", "first block balance",
                                              "quartet balance"]})
        else:
            same(record["flags"],{})
    out["greedy"] = independent.greedy_witness()
    return out


if __name__ == "__main__":
    reports = "--people" in sys.argv
    for part in PARTS:
        if reports or part.split("-")[0] not in REPORTS:
            print(part, len(replay(part)["parts"]))
    result = review(reports)
    same((HERE/"comparison.svg").read_text(),result.pop("chart"))
    print(result)
