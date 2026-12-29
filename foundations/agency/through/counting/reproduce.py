"""Check the sequential count, the meter and both earlier observer controls."""
from hashlib import sha256
from importlib import import_module
import json
from pathlib import Path
import sys
from ..imprint import reproduce as prior
from ..reproduce import equal

ROOT = Path(__file__).parent
STUDIES = ("window","rate","walk","risk")
EARLIER = (*prior.STUDIES,*prior.EARLIER)


def source(name):
    if name not in STUDIES:
        raise ValueError(name)
    target = json.loads((ROOT/("counting"+name+".json")).read_text())
    for path,digest in target["sources"].items():
        if sha256(Path(path).read_bytes()).hexdigest()!=digest:
            raise ValueError(path)
    return import_module("."+name+"_study",__package__),target


def calculate(name,part=0,total=1):
    if name in EARLIER:
        return prior.calculate(name,part,total)
    mod,_ = source(name)
    return {k:mod.evaluate(k) for k in ("tests",*mod.PARTS)[part::total]}


def verify(name,rows):
    if name in EARLIER:
        return prior.verify(name,rows)
    mod,target = source(name)
    if set(rows)!={"tests",*mod.PARTS}:
        raise ValueError("coverage")
    audit = mod.review(rows)
    flags = []
    # The pre-existing order control failed in two batches. Require that exact
    # failure as well as equality of every stored value on a fresh replay.
    expected = ["order"] if name=="risk" else []
    if (any(row["flags"] for row in rows.values()) or audit["flags"]!=expected
            or target["flags"]!=({"review":expected} if expected else {})):
        flags.append("flags")
    missed = []
    if name=="risk":
        missed = sorted(k for k,r in rows.items()
                        if "order" in r and (r["order"]<=.001 or r["xor"]<=.01))
        if missed!=["31","55"]:
            flags.append("order control changed")
    for key,data in (("results",rows),("audit",audit)):
        if not equal(target[key],json.loads(json.dumps(data,allow_nan=False))):
            flags.append(key)
    return dict(flags=flags,tests=audit["tests"],arms=len(mod.PARTS),files=len(target["sources"]),
                scientific_flags=audit["flags"],missed_batches=missed)


if __name__=="__main__":
    for key in sys.argv[1:] or (*STUDIES,*EARLIER):
        result = verify(key,calculate(key))
        print(key,result)
        if result["flags"]:
            raise SystemExit(1)
