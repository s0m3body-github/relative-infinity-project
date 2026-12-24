"""Preserve registered cases alongside the conditional action comparisons."""
from collections import Counter
import sys
import unittest

from rip_queue.science import work, evidence, verdict
from rip_queue.data import sha, save
from rip_queue.parallel_reductions import parents

GROUPS=16
PREPARATIONS=("ideal","stage-survival")


def register(preparation):
    from simulator.evidence import evaluate
    from simulator.parity import assess
    reports=evaluate(preparation)
    audit=assess(reports,preparation)
    path=work()/"raw"/"register.json"
    save(path,dict(reports=reports,audit=audit))
    selected=[dict(case=z["case"],criterion=z["criterion"],candidate=z["status"],
                   standard=z["standard"]["status"],n=len(z["comparison"]["points"]))
              for z in reports if z["case"]=="s2-moving-clock" or z["case"].startswith("mercury-")]
    if not {"s2-moving-clock","mercury-range","mercury-linear-clock"}<={x["case"] for x in selected}:
        raise ValueError("missing protected observation")
    return dict(preparation=preparation,cases=len(reports),selected=selected,sha256=sha(path),
                status=dict(Counter(z["status"]+"/"+z["standard"]["status"] for z in reports)),
                open_targets=audit["open_targets"],gate=audit["numerical_gate"])


def group(index):
    from pathlib import Path
    import simulator
    base=Path(simulator.__file__).parent
    modules=sorted("simulator."+f.stem for f in base.glob("test*.py"))
    assigned=modules[index::GROUPS]
    if not assigned:
        raise ValueError("empty group")
    suite=unittest.defaultTestLoader.loadTestsFromNames(assigned)
    result=unittest.TextTestRunner().run(suite)
    return dict(group=index,modules=assigned,total_modules=len(modules),
                tests=result.testsRun,ok=result.wasSuccessful(),
                failures=[[str(t),log[-900:]] for t,log in result.failures+result.errors],
                skipped=[[str(t),reason] for t,reason in result.skipped])


def summary():
    inputs,hashes=parents(("progress-action-register","progress-action-tests"))
    groups={}
    registers={}
    for p,files in inputs:
        z=files["check.json"]
        if "group" in p:
            if z["group"]!=int(p["group"]):
                raise ValueError("test group")
            groups[z["group"]]=z
        else:
            if z["preparation"]!=p["preparation"]:
                raise ValueError("preparation")
            registers[z["preparation"]]=z
    if set(groups)!=set(range(GROUPS)) or set(registers)!=set(PREPARATIONS):
        raise ValueError("missing checks")
    modules=[m for r in groups.values() for m in r["modules"]]
    if len(set(modules))!=len(modules) or any(r["total_modules"]!=len(modules) for r in groups.values()):
        raise ValueError("test coverage")
    return dict(tests=sum(r["tests"] for r in groups.values()),groups=groups,
                ok=all(z["ok"] for z in groups.values()),registers=registers,inputs=hashes)


if __name__=="__main__":
    arg=sys.argv[1]
    if arg=="score":
        row=summary()
        ok=row["ok"] and all(z["gate"]=="covered" for z in row["registers"].values())
    elif arg in PREPARATIONS:
        row=register(arg)
        ok=row["gate"]=="covered"
    else:
        row=group(int(arg))
        ok=row["ok"]
    evidence("check",row)
    verdict("pass" if ok else "gap")
