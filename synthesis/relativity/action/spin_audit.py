"""Join the two six-year rankings without re-selecting any histories."""
from itertools import product
from pathlib import Path
import json
from rip_queue.parallel_reductions import verified_steps
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import early_selection as es

SOURCES = {
    "action-early-selection-score": ("aa0936be06fec24ca9801bfc53849168c1c30760",None),
    "action-early-spin-score": ("62abe2df5f4fc9d88c776bd3d2828e879a23965d",list(es.ARCHIVE_SPIN)),
}


def validate(data,spin):
    if (data.get("spin")!=spin or data["steps"]!=es.STEPS or len(data["inputs"])!=432
            or data["order"]!=["earlier","orbit","estimators","visits"]
            or data["modes"]!=list(es.dt.MODES) or data["folds"]!=list(es.dt.FOLDS)):
        raise ValueError("calibration or outcomes")
    w = data["winners"]
    keys = {f"{m}/{g}/{d}/{p}" for m,g,d,p in product(es.e.e.MODELS,es.GAL,es.DOMAINS,es.PICK)}
    if set(w)!=keys: raise ValueError("incomplete search")
    for tag,a in w.items():
        name,g,domain,mode = tag.split("/")
        if domain!="envelope" and str(a["distance"])!=domain:
            raise ValueError("changed distance")
        if w[f"{name}/{g}/envelope/{mode}"]["loss"]>a["loss"]:
            raise ValueError("missed candidate in envelope")
        if mode=="coarse" and ((a["index"]%es.STEPS)%2 or
                              w[f"{name}/{g}/{domain}/projected"]["loss"]>a["loss"]):
            raise ValueError("nested grid")
        if len(a["checks"])!=4 or len(a["later"])!=7:
            raise ValueError("missing outcome")
    return w


def identity(a):
    return [a["key"],a["distance"],a["index"]]


def contrast(a,b):
    return dict(changed=identity(a)!=identity(b),checks=[a["checks"],b["checks"]],
                distance=[a["distance"],b["distance"]],loss_delta=b["loss"]-a["loss"],
                decay_delta=b["rate"]-a["rate"],
                free_clock_delta=b["later"]["nominal"]["free"]-a["later"]["nominal"]["free"])


def audit():
    rows,hashes = {},{}
    for path in sorted(Path("/parents").glob("*.json")):
        d = json.loads(path.read_bytes())
        r = d["run"]
        recipe = r["recipe"]
        revision,spin = SOURCES[recipe]
        if (recipe in rows or path.stem!=r["id"] or r["revision"]!=revision
                or r["status"]!="completed" or not verified_steps(r,d["receipts"])):
            raise ValueError("unexpected selection run")
        hashes[r["id"]] = sha(path)
        rows[recipe] = validate(d["files"]["readings.json"]["data"],spin)
    old,new = (rows[k] for k in SOURCES)
    pairs = {k:contrast(old[k],new[k]) for k in sorted(old)}
    finer = {k:contrast(new[k],new[k.removesuffix("coarse")+"projected"])
             for k in sorted(new) if k.endswith("/coarse")}
    return dict(inputs=hashes,spin=pairs,refinement=finer,
                changes=[k for k,a in pairs.items() if a["changed"]],
                outcomes=[k for k,a in pairs.items() if a["checks"][0]!=a["checks"][1]],
                earlier_all=[k for k in sorted(new) if all(new[k]["checks"])],
                later_all=[k for k in sorted(old) if all(old[k]["checks"])])


if __name__=="__main__":
    evidence("audit",audit())
    verdict("diagnostic")
