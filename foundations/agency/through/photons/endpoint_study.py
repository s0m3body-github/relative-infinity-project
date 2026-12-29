"""Retain the uncorrected residual and audit the finite-count endpoint."""
import json
from rip_queue.science import dataset
from .batch import submit,tests,ROOT
from . import units_study as source
from .port_study import residuals
from .endpoint import scan,spikes
from .trials import flashes

PARTS = [str(n) for n in range(61)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_endpoint")
    i = int(k)
    if i<28:
        z = flashes(i,dataset("agency-flashes"))
        return dict(flags=[],task=z["task"],data=scan((r["low"],r["high"],r["gap"])
                for r in z["rows"] if r["high"]!=r["low"]))
    # The first portability batch missed the worker which reported a difference.
    # Replicate the same all-epoch reduction, keep the platform variations.
    rows = {j:source.evaluate(j) for j in ("tests",*source.PARTS)}
    audit = source.review(rows)
    base = json.loads((ROOT/"lightunits.json").read_text())["audit"]
    changed = residuals(base["variants"],audit["variants"],"variants")
    data = spikes(rows[str(i-28)]["items"])
    return dict(flags=rows["tests"]["flags"],changed=changed,primary=audit["flags"],data=data)


def review(rows):
    results = [rows[k] for k in PARTS]
    def total(items):
        return list(map(sum,zip(*items,strict=True)))
    human = {task:total([x["data"] for x in results[:28] if x["task"]==task])
             for task in ("Detection","Discrimination")}
    group = results[28:]
    spike = [total([x["data"][j] for x in group]) for j in range(4)]
    patterns = sorted(set(json.dumps([x["changed"],x["primary"]]) for x in group))
    flags = [] if sum(z[0] for z in human.values())==168 and all(z[0]==768 for z in spike) else ["count"]
    return dict(flags=flags,tests=rows["tests"]["tests"],variants=[json.loads(s) for s in patterns],
                different=sum(bool(x["changed"]) for x in group),human=human,spikes=spike)


if __name__=="__main__":
    submit("lightendpoint",PARTS,["lightunits.json","units_study.py","port_study.py","units.py",
            "single.py","single_study.py","test_endpoint.py","endpoint.py","overlap.py",
            "trials.py","choice.py","gate.py","../reproduce.py"],evaluate,review)
