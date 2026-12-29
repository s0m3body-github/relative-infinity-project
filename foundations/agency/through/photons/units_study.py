"""Probe the flash unit discrepancy and the influence of epoch removal."""
import json
import os
from rip_queue.science import dataset
from .batch import submit,tests,ROOT
from .gate import FILES,summarize
from .units import challenge
from ..reproduce import equal

PARTS = [str(n) for n in range(33)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_units")
    folder = dataset("agency-flashes")
    return dict(flags=[],items=[challenge(p,folder) for p in FILES[int(k)::len(PARTS)]])


def review(rows):
    base = json.loads((ROOT/"lightgate.json").read_text())["audit"]
    data = [u for k in PARTS for u in rows[k]["items"]]
    summary = {}
    for i,name in enumerate(("primary","rate","all","all_rate")):
        summary[name] = summarize([z["reports"][i] for z in data])
    flags = [] if equal(summary["primary"],{k:v for k,v in base.items()
                                            if k not in ("flags","tests")}) else ["primary"]
    return dict(flags=flags,tests=rows["tests"]["tests"],
                affected=sum(z["affected"] for z in data),
                newer=sum(z["reports"][0]["kind"]=="new" for z in data),variants=summary)


def repeat():
    os.environ.setdefault("RIP_DATASETS",json.dumps({"agency-flashes":"."}))
    rows = {k:evaluate(k) for k in ("tests",*PARTS)}
    target = json.loads((ROOT/"lightunits.json").read_text())
    from hashlib import sha256
    for path,digest in target["sources"].items():
        if sha256(ROOT.parents[3].joinpath(path).read_bytes()).hexdigest()!=digest:
            raise ValueError(path)
    if any(v["flags"] for v in rows.values()) or target["flags"] or not equal(review(rows),target["audit"]):
        raise SystemExit("unit comparison changed")
    print("Both conventions and both epoch selections matched")


if __name__=="__main__":
    submit("lightunits",PARTS,["acquire.py","files.json","choice.py","overlap.py",
           "units.md","test_units.py","trials.py","units.py","gate.py","lightgate.json",
           "../reproduce.py","../../../../rip_queue/datasets/agency-flashes.sha256"],evaluate,review)
