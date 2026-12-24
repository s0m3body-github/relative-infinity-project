"""Cross the committed forecast with every signed trajectory, including failures."""
from itertools import product
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import blind, forecast
from .review import read, HERE


def assess(prediction,field,control):
    limits = forecast.LIMITS
    expect = sorted(prediction["predicted"],key=lambda r:(r["velocity"],r["Q"]))
    issues = list(prediction["flags"])
    counts = [len(v["found"]) for v in field]
    blanks = [len(v["found"]) for v in control]
    if counts[1:]!=[len(expect)]*2:
        issues.append("count")
    if any(blanks):
        issues.append("linear detection")
    for group in (field,control):
        for run in group:
            err = {k:abs(run["final"][k]-v) for k,v in run["initial"].items()}
            if max(err["Q"],err["P"])>1.e-7 or err["E"]>.001:
                issues.append("conservation")
    errors = []
    keys = [("velocity","speed"),("Q","Q"),("centre_rate","frequency")]
    for h in range(max(len(expect),*counts)):
        def index(seq):
            return seq[h] if h<len(seq) else None
        ref = index(expect)
        obs = [index(v["found"]) for v in field]
        def delta(f,g):
            if f is None or g is None:
                return None
            return {k:f[k]-g[k] for k,_ in keys}
        late = delta(obs[2],ref)
        mesh = delta(obs[2],obs[1])
        for prefix,d in (("",late),("mesh_",mesh)):
            if d is not None:
                issues.extend(prefix+tag for k,tag in keys if abs(d[k])>limits[prefix+tag])
        errors.append(dict(expected=ref,readings=obs,delta=late,mesh=mesh))
    return dict(predicted=len(expect),counts=counts,linear=blanks,issues=sorted(set(issues)),
                outcome="flagged" if issues else "recovered" if expect else "empty",
                by_order=errors,field=field,control=control)


def evaluate():
    source = blind.archive()
    rows,hashes = collect("recurring-blind-run",blind.GRID,lambda r:r["inputs"]==source)
    locked = read("forecast")
    if locked["limits"]!=forecast.LIMITS or locked["code"]!=sha(Path(forecast.__file__)):
        raise ArithmeticError("changed forecast rules")
    groups = {}
    for sep,phase in product(blind.GRID["separation"],blind.GRID["phase"]):
        key = sep+"/"+phase
        groups[key] = assess(locked["groups"][key],
            *[[rows[sep,phase,law,n] for n in blind.GRID["resolution"]] for law in ("0","linear")])
    if set(groups)!=set(locked["groups"]):
        raise ArithmeticError("changed study population")
    return dict(inputs=hashes,archive=source,forecast=sha(HERE/"forecast.json"),groups=groups,
                outcomes={k:r["outcome"] for k,r in groups.items()},
                flags={k:r["issues"] for k,r in groups.items() if r["issues"]})


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
