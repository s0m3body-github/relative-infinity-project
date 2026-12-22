"""Reapply the frozen cuts to returned roots and tracks, including flagged cases."""
import json
from itertools import product
from pathlib import Path

DATA = Path(__file__).parent / "data"
LIMITS = dict(speed=.005,Q=.05,frequency=.002,mesh_speed=.002,mesh_Q=.02,
              mesh_frequency=.001,min_Q=.25,max_speed=.37,charge_window=32,
              max_rms=16.,max_Q_change=.05,max_fit_error=2.5)


def select(first,last):
    def order(row):
        return sorted(row["roots"],key=lambda w:(round(w["velocity"],6),w["angle"]))
    a,b = order(first),order(last)
    flags = []
    if any(v["issues"] or v["winding"]!=len(v["roots"]) for v in (first,last)):
        flags.append("unresolved cell")
    if len(a)!=len(b) or any(max(abs(r[k]-s[k]) for k in ("angle","rapidity"))>1.e-5
                              for r,s in zip(a,b)):
        flags.append("different grids")
    if any(not any(abs(r["velocity"]+s["velocity"])<1.e-5 and abs(r["Q"]-s["Q"])<1.e-5
                   for s in b) for r in b):
        flags.append("symmetry")
    predicted = [r for r in b if r["Q"]>=LIMITS["min_Q"] and abs(r["velocity"])<=LIMITS["max_speed"]]
    return dict(count=len(predicted),predicted=predicted,flags=flags,all_roots=b,
                coarse=first,fine=last)


def assess(prediction,field,control):
    limits = LIMITS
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


def require(ok, label):
    if not ok:
        raise ValueError(label)


def verify():
    guesses = json.loads((DATA / "forecast.json").read_text())
    observed = json.loads((DATA / "spatial.json").read_text())
    require(guesses["limits"] == LIMITS, "changed thresholds")
    cases = [f"{s}/{j}" for s, j in product((11, 15), (3, 11, 19, 27, 0, 16))]
    require(set(cases) == set(observed["groups"]) == set(guesses["groups"]), "population")
    counts = {"recovered": 0, "missed": 0, "ineligible": 0}
    for key in cases:
        pred, data = guesses["groups"][key], observed["groups"][key]
        for kind, step in (("coarse", "16"), ("fine", "32")):
            params = pred[kind]["parameters"]
            require(params["scan"] == step and params["separation"] + "/" + params["phase"] == key, key)
        require(select(pred["coarse"], pred["fine"]) == pred, (key, "forecast"))
        for channel, law in (("field", "0"), ("control", "linear")):
            for run, n in zip(data[channel], ("16", "32", "64"), strict=True):
                params = run["parameters"]
                require((params["law"], params["resolution"]) == (law, n), key)
                require(params["separation"] + "/" + params["phase"] == key, key)
                for track in run["found"]:
                    require(not track["issues"] and len(track["amounts"]) == 41, key)
                    require(track["Q"] >= .25 and abs(track["velocity"]) <= .37, key)
                    require(track["width"] <= 16 and track["variation"] <= .05, key)
                    require(track["position_error"] <= 2.5, key)
        result = assess(pred, data["field"], data["control"])
        require(result == data and result["outcome"] == observed["outcomes"][key], (key, "score"))
        require(result["linear"] == [0, 0, 0], (key, "linear control"))
        status = ("ineligible" if pred["flags"] else
                  "missed" if result["issues"] else "recovered")
        counts[status] += 1
        print(key, result["predicted"], result["counts"], status, result["issues"])
    require(counts == {"recovered": 7, "missed": 3, "ineligible": 2}, counts)
    print("Spatial comparison", counts)


if __name__ == "__main__":
    verify()
