"""Physical one- and two-channel readers. Infer from overlapping records only."""
from itertools import combinations
from math import sqrt
from pathlib import Path
import numpy as np
from simulator.observation import World, infer, obs, project
from ..reflector.batch import run, tests
from . import decision

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("prediction-protocol.md","prediction-push.json","decision.py",
                                 "test_prediction.py","observer-access.json")]
FILES += ["simulator/observation.py","simulator/observer_register.py"]
PARTS = {f"{n}-{k}":(n,k) for k in range(9) for n in range(9)}
ARMS = ("single","both")
SIZES = (128,256)


def overlap(a,b):
    if len(a)!=len(b):
        raise ValueError("different protocols")
    return all(abs(x-y)<=.02 for x,y in zip(a,b,strict=True))


def ambiguity(rows):
    # Every indistinguishable pair has a common reading. Conversely, for a
    # scalar prediction the two extrema at any reading form such a pair.
    pairs = [[i,j] for i,j in combinations(range(len(rows)),2)
             if overlap(rows[i][0],rows[j][0])]
    def gap(i,j):
        return abs(rows[i][1]-rows[j][1])
    return dict(pairs=pairs,conflicts=[[i,j] for i,j in pairs if gap(i,j)>.02],
                radius=max((gap(i,j)/2 for i,j in pairs),default=0.))


def prepare(n,k,arm):
    state,cuts,spec = decision.prepare("unblanked",n)
    x,p,m,z,links = state
    permutation = np.random.default_rng(25817).permutation(8)
    for i,slot in enumerate(permutation):
        index = spec["writes"][8+slot]["index"]
        z[index,:2] = (1.,0.) if i<k else (1/sqrt(2),)*2
    reader = spec["readers"][0][0]
    if arm=="single":
        links = links[~((links[:,0]==2)&(links[:,1]==reader))].copy()
    return (x,p,m,z,links),cuts,spec["readers"]


def trial(n,k,arm,size):
    state,cuts,readers = prepare(n,k,arm)
    x,p,m,z,links = state
    snapshots,e0,p0,de,dp = decision.evolve(*state,cuts,size,False)
    first,second = readers
    shot = snapshots[2]
    world = World.from_arrays(shot[:,0].real,shot[:,1].real,m,shot[:,2:],links)
    local = project(world,first[0])
    record = obs(local,second=arm=="both")
    available = [record.first] if record.second is None else [record.first,record.second]
    # The unconnected mode and future inputs are for the external audit only.
    inputs = []
    for b in world.bodies[first[1]+1:]:
        inputs.append([b.x,b.p,b.mass,*decision.amplitudes(b.modes)])
    return dict(record=available,compatible=list(infer(record)),monitor=obs(local).second,
                target=float(snapshots[-1,second[1],1].real/m[second[1]]),
                energy_error=de,momentum_error=dp,energy=e0,momentum=p0,inputs=inputs)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_prediction")
    n,k = PARTS[part]
    flags = []
    desired = 4/3 if (n+k)%9 in (0,1,2,7,8) else 0.
    inputs = None
    profiles = {}
    for arm in ARMS:
        data = []
        for size in SIZES:
            row = trial(n,k,arm,size)
            current = row.pop("inputs")
            if inputs is None:
                inputs = current
            if inputs!=current:
                # The free flight start times may round differently with refinement.
                if not np.allclose([v[0] for v in inputs],[v[0] for v in current],atol=1.e-10,rtol=0.) or any(
                        a[1:]!=b[1:] for a,b in zip(inputs,current,strict=True)):
                    flags.append("incoming states")
            if (row["energy_error"]>=1.e-5 or row["momentum_error"]>=1.e-8
                    or abs(row["target"]-desired)>=1.e-4):
                flags.append(f"{arm}-{size} dynamics")
            expected = [n] if arm=="both" else sorted({n,(-n)%9})
            if row["compatible"]!=expected:
                flags.append(f"{arm}-{size} nominal calibration")
            if arm=="single" and abs(row["monitor"])>=1.e-10:
                flags.append("disconnected")
            data.append(row)
        a,b = data
        error = max(abs(x-y) for x,y in zip([*a["record"],a["target"]],
                                              [*b["record"],b["target"]],strict=True))
        if error>=1.e-4:
            flags.append("refinement "+arm)
        profiles[arm] = dict(data=data,refinement=error)
    for a,b in zip(profiles["single"]["data"],profiles["both"]["data"],strict=True):
        if max(abs(a["target"]-b["target"]),abs(a["record"][0]-b["record"][0]))>=1.e-4:
            flags.append("backreaction")
    return dict(profiles=profiles,inputs=inputs,flags=flags)


def review(rows):
    flags,summary = [],{}
    for k in range(9):
        if any(rows[f"{n}-{k}"]["inputs"]!=rows[f"0-{k}"]["inputs"] for n in range(9)):
            flags.append(f"future inputs {k}")
    max_change = 0.
    for arm in ARMS:
        for index,size in enumerate(SIZES):
            def get(n,k):
                return rows[f"{n}-{k}"]["profiles"][arm]["data"][index]
            results = []
            for k,expected in enumerate((0,2,4,3,1,1,3,4,2)):
                values = [(get(n,k)["record"],get(n,k)["target"]) for n in range(9)]
                for n,(record,_) in enumerate(values):
                    for a,b in zip(record,get(n,0)["record"],strict=True):
                        max_change = max(max_change,abs(a-b))
                outcome = ambiguity(values)
                pairs,conflicts = (4,expected) if arm=="single" else (0,0)
                if (len(outcome["pairs"])!=pairs or len(outcome["conflicts"])!=conflicts
                        or abs(outcome["radius"]-(2/3 if conflicts else 0.))>=1.e-4):
                    flags.append([arm,size,k])
                results.append(outcome)
            summary[f"{arm}-{size}"] = results
    if max_change>=1.e-10:
        flags.append("earlier record changed with later inputs")
    all_profiles = [rows[p]["profiles"][a] for p in PARTS for a in ARMS]
    return dict(summary=summary,earlier_change=max_change,
                refinement=max(r["refinement"] for r in all_profiles),
                balance={key:max(v[key] for r in all_profiles for v in r["data"])
                         for key in ("energy_error","momentum_error")},flags=flags)


if __name__=="__main__":
    run("observer-prediction",(*PARTS,"tests"),FILES,evaluate,review)
