"""Reproduce the original aggregate and test the archived-run linkage."""
from collections import Counter
from hashlib import sha256
import json
from rip_queue.science import dataset
from .audit import inspect, linkage
from .batch import ROOT, submit, tests
from .prepare import SLICES
from .screen import sensitivity, contrast
from .screen_study import read, review as original, PARTS, MANIFEST


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.test_audit","foundations.agency.through.test_screen")
    root = dataset("agency-eeg")
    row = read(k,root)
    error = 0.
    reasons = []
    for key,spec in MANIFEST["files"].items():
        if not key.startswith(k+"."):
            continue
        name = key.split(".")[1]
        if "short_bytes" in spec:
            reasons.append("short")
            continue
        blob = (root/SLICES/(key+".bin")).read_bytes()
        if sha256(blob).hexdigest()!=spec["raw"]:
            raise ValueError("digest")
        idx = inspect(blob)
        if isinstance(idx,str):
            if name in row["valid"]:
                row["flags"].append("different inclusion")
            reasons.append(idx)
        else:
            for ms,entries in idx.items():
                for col,v in entries.items():
                    error = max(error,abs(v-row["valid"][name][ms][col]))
    if error>1e-12:
        row["flags"].append("second implementation")
    return dict(row, max_difference=error, reasons=reasons)


def review(rows):
    frozen = json.loads((ROOT/"throughscreen.json").read_text())["audit"]
    check = original({**rows,"tests":{"tests":frozen["tests"]}})
    flags = []
    if check!=frozen:
        flags.append("original changed")
    labels = MANIFEST["conditional_keys"]
    scores = {}
    for ms in ("20","40"):
        chosen = {}
        for person in PARTS:
            archive = {key.split(".")[1] for key in MANIFEST["files"] if key.startswith(person+".")}
            values = {k:v[ms]["score"] for k,v in rows[person]["valid"].items()}
            use = linkage(archive,values,MANIFEST["episodes"][person])
            if use:
                chosen[person] = use
        # Both sets carry identical pre-awakening data here. This lets the
        # original sensitivity routine apply its exact overlap requirement.
        dual = {p:{**z,**{"sed2"+k[-1]:v for k,v in z.items()}} for p,z in chosen.items()}
        scores[ms] = dict(reports=contrast(chosen,labels,True),
                          sensitivity=sensitivity(dual,labels))
    digests = [spec["raw"] for spec in MANIFEST["files"].values() if "raw" in spec]
    return dict(flags=flags, tests=rows["tests"]["tests"], reproduced=check==frozen,
                windows=len(digests), unique=len(set(digests)), scores=scores,
                max_difference=max(rows[k]["max_difference"] for k in PARTS),
                exclusions=Counter(tag for p in PARTS for tag in rows[p]["reasons"]))


if __name__=="__main__":
    submit("throughaudit", PARTS, ["audit-plan.md","audit.py","test_audit.py","prepare.py",
           "files.json","screen.py","screen_study.py","test_screen.py","throughscreen.json",
           "../../../rip_queue/datasets/agency-eeg.sha256"],evaluate,review)
