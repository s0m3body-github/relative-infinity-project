"""Verify the issued summaries, with no scheduler required for external readers."""
from importlib import import_module
from hashlib import sha256
from pathlib import Path
import json
from math import isclose
import os
import sys

ROOT = Path(__file__).parent
STUDIES = ("return","tag","filter","optics","screen","audit")


def equal(a,b):
    if isinstance(a,dict):
        return a.keys()==b.keys() and all(equal(a[k],b[k]) for k in a)
    if isinstance(a,list):
        return len(a)==len(b) and all(equal(x,y) for x,y in zip(a,b))
    if isinstance(a,float):
        return isclose(a,b,abs_tol=1e-14,rel_tol=0.)
    return a==b


def replay(name):
    if name not in STUDIES:
        raise ValueError(name)
    mod = import_module("."+name+"_study", __package__)
    target = json.loads((ROOT/("through"+name+".json")).read_text())
    for path,digest in target["sources"].items():
        if sha256(Path(path).read_bytes()).hexdigest()!=digest:
            raise ValueError(path)
    rows = {k:mod.evaluate(k) for k in ("tests",*mod.PARTS)}
    audit = mod.review(rows)
    def clean(x):
        return json.loads(json.dumps(x,allow_nan=False))
    flags = []
    if any(row["flags"] for row in rows.values()) or audit["flags"] or target["flags"]:
        flags.append("flags")
    if not equal(target["audit"], clean(audit)):
        flags.append("audit")
    if "results" in target and not equal(target["results"], clean(rows)):
        flags.append("details")
    return dict(flags=flags, tests=audit["tests"], arms=len(mod.PARTS), files=len(target["sources"]))


if __name__=="__main__":
    os.environ.setdefault("RIP_DATASETS", json.dumps({"agency-eeg":"."}))
    for key in sys.argv[1:] or STUDIES:
        result = replay(key)
        print(key, result)
        if result["flags"]:
            raise SystemExit(1)
