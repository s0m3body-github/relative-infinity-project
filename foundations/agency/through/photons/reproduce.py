"""Replay each complete comparison without a scheduler from the project root."""
from importlib import import_module
from hashlib import sha256
from pathlib import Path
import json
import os
import sys

from ..reproduce import equal

ROOT = Path(__file__).parent
STUDIES = ("limit","vision","gate","pixels","depth","pool","sequence")


def source(name):
    if name not in STUDIES:
        raise ValueError(name)
    target = json.loads((ROOT/("light"+name+".json")).read_text())
    for path,digest in target["sources"].items():
        if sha256(Path(path).read_bytes()).hexdigest()!=digest:
            raise ValueError(path)
    return import_module("."+name+"_study", __package__),target


def calculate(name,part=0,total=1):
    mod,_ = source(name)
    return {k:mod.evaluate(k) for k in ("tests",*mod.PARTS)[part::total]}


def verify(name,rows):
    mod,target = source(name)
    if set(rows)!={"tests",*mod.PARTS}:
        raise ValueError("coverage")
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
    os.environ.setdefault("RIP_DATASETS", json.dumps({"agency-flashes":"."}))
    for key in sys.argv[1:] or STUDIES:
        result = verify(key,calculate(key))
        print(key, result)
        if result["flags"]:
            raise SystemExit(1)
