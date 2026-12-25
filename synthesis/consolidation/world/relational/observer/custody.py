"""Hand off retained populations without replacing them by decoded bits."""
import json
import numpy as np
from . import lanes, program as p
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = p.FILES+lanes.FILES+[HERE/f for f in ("program.py","lanes.py","test_custody.py",
    "custody-protocol.md","custody-push.json","observer-lanes.json","observer-program.json")]
PARTS = ["tests"]+[f"archive-{i}" for i in range(24)]+[
    f"{mode}-{r}" for r in lanes.CONTROLS for mode in ("plus","minus")]


def differences(pairs):
    return abs(pairs[:,0])**2-abs(pairs[:,1])**2


def challenge(r,stored,states):
    pop = np.sin(p.read(stored,states))**2
    fired = p.target(pop)
    count = (pop>p.THRESHOLD).sum(axis=0)
    ref = p.reference(r)
    margin = (pop[r]-p.THRESHOLD)*(2*ref-1)
    pop[r] = 0.
    alt = p.THRESHOLD-float(pop.max())
    bad = np.flatnonzero((ref!=fired)|(count!=ref))
    return dict(rank=r,stops=len(ref),drift=float(np.max(abs(stored-p.ORIENT[r]))),
                signed_margin=float(margin.min()),unmatched=alt,wrong=bad.tolist(),
                flags=[] if not len(bad) and margin.min()>0 and alt>0 else ["prediction"])


def refined(r,sign,states):
    history = []
    for size in (2048,4096,8192):
        f,balance,local = lanes.load(p.c.sample(r,sign),size)
        flight = lanes.deliver(f)
        z = challenge(r,differences(flight["pairs"]),states)
        outputs = lanes.targets(flight["pairs"],size)
        peak = np.array(balance)+outputs["budget"]
        if peak[0]>=2.e-5 or max(peak[1:])>=1.e-8:
            z["flags"].append("combined")
        deviation = float(np.max(abs(np.array(outputs["speeds"])+.5*np.array(p.c.bits(r,"gray")))))
        if deviation>=1.e-5:
            z["flags"].append("output")
        history.append(dict(size=size,peak_bound=peak.tolist(),station=balance,local=local,
                            target_error=deviation,pairs=flight["pairs"].tolist(),**z))
        if not z["flags"]:
            break
    return dict(history=history,flags=history[-1]["flags"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_custody")
    mode,i = part.split("-")
    states = p.advance(p.H)
    if mode!="archive":
        return refined(int(i),1 if mode=="plus" else -1,states)
    rows = json.loads((HERE/"observer-lanes.json").read_bytes())["results"]
    # A separate diagnostic using only the exported population and the
    # prepared unit total, rather than both retained amplitudes.
    trials = [challenge(v["rank"],1-2*np.array(v["out"]["output"]),states)
              for row in rows.values() for v in row.get("runs",[]) if v["rank"]%24==int(i)]
    return dict(trials=trials,flags=[v["rank"] for v in trials if v["flags"]])


def review(rows):
    a = [z for r in rows.values() for z in r.get("trials",[])]
    b = [v["history"][-1] for v in rows.values() if "history" in v]
    def extent(items):
        return dict(cases=len(items),trials=sum(z["stops"] for z in items),
                    drift=max(z["drift"] for z in items),tightest=min(z["signed_margin"] for z in items),
                    missed=sum(len(z["wrong"]) for z in items))
    return dict(exported=extent(a),retained=extent(b),
                combined=np.max([z["peak_bound"] for z in b],axis=0).tolist(),
                rejected=sum(len(z["history"])-1 for z in rows.values() if "history" in z),
                flags=[] if sorted(z["rank"] for z in a)==list(range(p.N))
                and len(b)==2*len(lanes.CONTROLS) else ["coverage"])


if __name__=="__main__":
    run("observer-custody",PARTS,FILES,evaluate,review)
