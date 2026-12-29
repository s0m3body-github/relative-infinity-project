"""Reproduce the two intensity conventions and tighten the data-processing test."""
from hashlib import sha256
from pathlib import Path
import json
from .batch import submit,tests,ROOT
from .single import compare
from . import units_study as source
from ..reproduce import equal

PARTS = source.PARTS


def evaluate(k):
    if k=="tests":
        previous = source.evaluate(k)
        current = tests("foundations.agency.through.photons.test_single")
        return dict(previous=previous,tests=previous["tests"]+current["tests"],
                    flags=previous["flags"]+current["flags"])
    return source.evaluate(k)


def differences(a,b,path="audit"):
    if equal(a,b):
        return []
    if isinstance(a,dict):
        return [v for k in a.keys()|b.keys()
                for v in differences(a.get(k),b.get(k),path+"."+k)]
    return [(path,a,b)]


def review(rows):
    prev = json.loads((ROOT/"lightunits.json").read_text())
    for name,digest in prev["sources"].items():
        if sha256(Path(name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    audit = source.review(dict(rows,tests=rows["tests"]["previous"]))
    residuals = differences(prev["audit"],audit)
    flags = [] if not residuals and not prev["flags"] else ["units"]
    items = [z for k in PARTS for z in rows[k]["items"]]
    result = {k:compare(items,j) for j,k in enumerate(("primary","rate","all","all_rate"))}
    for k,data in result.items():
        ref = audit["variants"][k]["groups"]
        if [data["full"][1],data["weighted"][1]]!=ref["ON_post"]["lower_outside"]:
            flags.append("independent ceiling")
    return dict(flags=flags,tests=rows["tests"]["tests"],residuals=residuals,variants=result)


if __name__=="__main__":
    submit("lightsingle",PARTS,["lightunits.json","units_study.py","test_single.py","single.py",
                               "../reproduce.py"],evaluate,review)
