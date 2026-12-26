"""Read the independent field targets only after freezing the four pointers."""
from functools import lru_cache
import json
from itertools import combinations
from math import cos,pi,sqrt
import numpy as np
from . import targets
from .bench import TIMES,BITS,GAINS

ARC = list(range(104,121))


@lru_cache(None)
def read(name):
    with (targets.HERE/name).open() as f:
        return json.load(f)


def sample(m,k):
    if k in targets.OLD and m!=120:
        key = f"fourth-{m}-{k//4}"
        with (targets.BASE/"propagation.json").open() as f:
            return json.load(f)["trials"][key]["snapshots"][-1]
    return read("targets.json")["results"][f"{m}-{k}"]["snapshots"][-1]


@lru_cache(None)
def tables(m,sides=1):
    return [sample(m,k)["right"]+(sample(m,k)["left"] if sides==2 else []) for k in ARC]


def disturbance(s,p,q):
    b = sum(sqrt(a*c) for a,c in zip(p,q,strict=True))
    return (s*max(0.,1-b)/2)**2


def assess(size,r):
    data = read("motion.json")
    key = f"{size}-{r}"
    specs = data["audit"]["specs"][key]
    batch = [data["results"][key+"-"+str(k)] for k in ARC]
    n = specs["n"]
    old = targets.OLD[::2 if size==3 else 1]
    calibrated = [ARC.index(k) for k in old]
    reserved = [ARC.index(k) for k in targets.NEW]
    flags = []
    goal = np.array([tables(m,r) for m in (60,90)])
    values = np.array([row["read"] for row in batch])
    diffs = values-goal
    def worst(z,i):
        return float(np.max(abs(z[:,i])))
    def missed(i):
        return [ARC[j] for j in i if worst(diffs,[j])>.01]
    def compare(trial):
        err = trial-goal
        return [worst(err,idx) for idx in (calibrated,reserved,slice(None))]
    keep = [row["modes"]["keep"] for row in batch]
    rounding = {}
    for b in BITS:
        rows = [row["errors"][str(b)] for row in batch]
        rounding[str(b)] = dict(worst=compare(np.array([x["read"] for x in rows])),
                                bound=max(x["bound"] for x in rows))
    perturbed = {}
    for law in ["boson",*map(str,GAINS)]:
        rows = [row["perturb"][law] for row in batch]
        perturbed[law] = dict(worst=compare(np.array([x["read"] for x in rows])),
                              left=[min(x["uncaptured"] for x in rows),max(x["uncaptured"] for x in rows)])
    timings = {str(t):compare(values*specs["timing"][str(t)][0]) for t in TIMES}
    reset = []
    for i,j in combinations(calibrated,2):
        s = ((5+4*cos(pi*(ARC[i]-ARC[j])/128))/9)**(.5*n)
        bound = disturbance(s,keep[i]["retained"],keep[j]["retained"])
        # A single binary window supplies a coarser independently accessible record.
        delta = max(0.,float(np.max(abs(goal[1,i]-goal[1,j])))-.02)
        coarse = (s*(1-sqrt(1-delta*delta))/2)**2
        loss = 1-min(keep[i]["source"],keep[j]["source"])
        if loss+1e-10<bound or bound+1e-10<coarse:
            flags.append("information bound")
        reset.append(dict(pair=[ARC[i],ARC[j]],overlap=s,position=bound,window=coarse,loss=loss))
    undo = max(abs(1-x["modes"]["undo"]["overlap"]) for x in batch)
    baseline = worst(diffs,calibrated)
    bare = perturbed["boson"]["worst"][0]
    if undo>=1e-10 or baseline>.01:
        flags.append("old")
    def span(field):
        weights = [keep[j][field] for j in calibrated]
        return [min(weights),max(weights)]
    return dict(size=size,r=r,old=baseline,ordinary=bare,undone=undo,
                position=span("overlap"),source=span("source"),blank=span("blank_color"),
                reset=reset,worst_reset_lower=max(x["position"] for x in reset),
                window_lower=max(x["window"] for x in reset),
                reserved=targets.NEW,missed=missed(reserved),failed_all=missed(range(17)),
                worst=compare(values),timing=timings,rounding=rounding,perturbed=perturbed,
                signed={str(m):(values-np.array(tables(m,r))).tolist() for m in (60,90,120)},
                coarse30=(values[reserved]-np.array(tables(30,r))[reserved]).tolist(),flags=flags)


def labels():
    # Diameter compatibility for every individual coordinate in both numerical tables.
    a = np.array([tables(m) for m in (60,90)])
    good = set()
    for i,j in combinations(range(17),2):
        if float(np.max(a[:,[i,j]].max(axis=(0,1))-a[:,[i,j]].min(axis=(0,1))))<=.02:
            good.add((i,j))
    # Certify optimality by a matching clique of incompatible rows.
    def ok(pair):
        return tuple(sorted(pair)) in good
    groups = []
    for i in range(17):
        for g in groups:
            if all(ok((j,i)) for j in g):
                g.append(i)
                break
        else:
            groups.append([i])
    witness = next((v for v in combinations(range(17),len(groups))
                    if not any(ok(y) for y in combinations(v,2))),None)
    if witness is None:
        return dict(flags=["lower bound"])
    width = max(float(np.max(np.ptp(a[:,g,:],axis=(0,1)))) for g in groups)
    gap = min(float(np.max(abs(a[0,i]-a[0,j]))) for i,j in combinations(witness,2))
    return dict(classes=[[ARC[j] for j in g] for g in groups],clique=[ARC[j] for j in witness],
                maximum=width,minimum=gap,flags=[] if width<.02 and gap>.02 else ["boundary"])


if __name__=="__main__":
    print(json.dumps({f"{s}-{r}":assess(s,r) for s in (3,5) for r in (1,2)},indent=2))
