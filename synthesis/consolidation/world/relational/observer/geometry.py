"""Remove a physical contact, test silent faults, and match the written action."""
import json
from itertools import combinations
from math import cos, pi, sin, sqrt
from pathlib import Path
import numpy as np
from simulator.observation import ReaderMemory, World, project, obs
from ..reflector.batch import run, tests
from . import decision, prediction

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("phase-protocol.md","phase-push.json","test_geometry.py",
                                 "decision.py","prediction.py","observer-prediction.json")]
FILES += ["simulator/observer_register.py","simulator/observation.py"]
PARTS = {f"{arm}-{i}":(arm,i) for i in range(9) for arm in ("s","matched","fault")}


def s_only(memory):
    if type(memory) is not ReaderMemory:
        raise TypeError("expected local modes")
    u,v = memory.second_pair
    return abs(v)**2-abs(u)**2


def candidates(s,c=None):
    """Apply the healthy nominal calibration, even to the failed receiver."""
    return [n for n in range(9) if abs(s-sin(pi*sin(2*pi*n/9)/3))<=.01 and
            (c is None or abs(c-sin(pi*cos(2*pi*n/9)/3))<=.01)]


def setup(n,k,arm):
    state,cuts,readers = prediction.prepare(n,k,"both")
    x,p,m,z,links = state
    first = readers[0][0]
    if arm in ("s","none","c"):
        allowed = {"s":2,"c":1,"none":-1}[arm]
        links = links[(links[:,1]!=first)|(links[:,0]==allowed)].copy()
    if arm=="fraction":
        for i in range(1,first):
            if z[i,1]==0.:
                z[i,:2] = sqrt((1+2/7)/2),sqrt((1-2/7)/2)
    return (x,p,m,z,links),cuts,readers


def trial(n,k,arm,size):
    state,cuts,readers = setup(n,k,arm)
    x,p,m,z,links = state
    snapshots,e,p0,de,dp = decision.evolve(*state,cuts,size,False)
    first,second = readers
    shot = snapshots[2]
    world = World.from_arrays(shot[:,0].real,shot[:,1].real,m,shot[:,2:],links)
    local = project(world,first[0])
    reading = s_only(local)
    # Only the audit and fault controls use C. The S-only decoder sees one scalar.
    c = obs(local).first
    t = float(snapshots[-1,second[1],1].real/m[second[1]])
    monitor = dict(energy=e,momentum=p0,energy_error=de,momentum_error=dp,
                   first_target=float(shot[first[1],1].real),second_target=t)
    if arm in ("s","c","none"):
        monitor.update(s=reading,unused_or_c=c,one=candidates(reading),both=candidates(reading,c))
    else:
        later = snapshots[-1]
        record = obs(project(World.from_arrays(later[:,0].real,later[:,1].real,m,later[:,2:],links),
                             second[0]))
        monitor.update(first=[c,reading],second=[record.first,record.second],
                       body=decision.amplitudes(snapshots[1,0,:]),
                       nearest=float(np.min(snapshots[1,1:first[0],0].real)),
                       outgoing_speed=float(np.min(snapshots[1,1:first[0],1].real)))
    return monitor,snapshots[1,first[0]:,:]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_geometry")
    arm,i = PARTS[part]
    rows,flags = {},[]
    if arm=="s":
        cases = [(n,i,"s") for n in range(9)]
    elif arm=="fault":
        cases = [(i,0,"c"),(i,0,"none")]
    else:
        cases = [(2,i,"full"),(7,i,"fraction"),(7,i,"full")]
    shared = None
    worst = 0.
    for n,k,mode in cases:
        key = str(n) if arm=="s" else mode if arm=="fault" else mode+str(n)
        runs = []
        for size in (128,256):
            row,incoming = trial(n,k,mode,size)
            if shared is None:
                shared = incoming
            worst = max(worst,float(np.max(abs(incoming-shared))))
            if row["energy_error"]>=1.e-5 or row["momentum_error"]>=1.e-8:
                flags.append([key,size,"balance"])
            if arm!="matched" and abs(row["first_target"])>=1.e-10:
                flags.append([key,size,"isolation"])
            if arm=="s" and (row["one"]!=[n] or abs(row["unused_or_c"])>=1.e-10):
                flags.append([key,size,"S"])
            if arm=="fault":
                expected = [0] if n==0 and mode=="c" else []
                if row["one"]!=[0] or row["both"]!=expected:
                    flags.append([key,size,"silent fault"])
            runs.append(row)
        keys = ("s","unused_or_c") if arm!="matched" else ("first","second")
        change = max(float(np.max(abs(np.subtract(runs[0][q],runs[1][q]))))
                     for q in (*keys,"second_target"))
        if change>=1.e-4:
            flags.append([key,"refinement"])
        rows[key] = dict(fine=runs[1],coarse=runs[0],change=change)
    if worst>=1.e-8:
        flags.append("incoming")
    diffs = {}
    if arm=="matched":
        for r in ("coarse","fine"):
            a,b = rows["full2"][r],rows["fraction7"][r]
            gap = {q:float(np.max(abs(np.subtract(a[q],b[q])))) for q in
                   ("energy","momentum","body","first","second","first_target","second_target")}
            if (max(gap[q] for q in ("energy","momentum","body"))>=1.e-8 or max(gap.values())>=1.e-4
                    or a["nearest"]<=1 or a["outgoing_speed"]<=0):
                flags.append(r+" equal action")
            diffs[r] = gap
    return dict(rows=rows,worst_input=worst,differences=diffs,flags=flags)


def review(rows):
    previous = json.loads((HERE/"observer-prediction.json").read_bytes())
    flags,comparisons = [],{}
    for r,size in enumerate(("coarse","fine")):
        controls,errors,gaps = [],[],[]
        for k in range(9):
            def get(n):
                return rows[f"s-{k}"]["rows"][str(n)][size]
            vals = [([get(n)["s"]],get(n)["second_target"]) for n in range(9)]
            for n in range(9):
                old = previous["results"][f"{n}-{k}"]["profiles"]
                intact = old["both"]["data"][r]
                errors.extend([abs(get(n)["s"]-intact["record"][1]),
                               abs(get(n)["second_target"]-intact["target"]),
                               abs(get(n)["second_target"]-old["single"]["data"][r]["target"])])
            gap = min((abs(vals[i][0][0]-vals[j][0][0]),i,j)
                      for i,j in combinations(range(9),2))
            gaps.append(gap)
            z = prediction.ambiguity(vals)
            controls.append([len(previous["audit"]["summary"][f"{key}-{(128,256)[r]}"][k]["pairs"])
                             for key in ("single","both")]+[len(z["pairs"])])
            if controls[-1]!=[4,0,0] or abs(gap[0]-.07036436)>=1.e-7:
                flags.append([size,k,"geometry"])
        if max(errors)>=1.e-4:
            flags.append([size,"prior records"])
        comparisons[size] = dict(minimum=min(gaps),half_gap=min(gaps)[0]/2,
            pairs_C_both_S=controls,old_discrepancy=max(errors))
    gaps = [rows[f"matched-{i}"]["differences"][r] for i in range(9) for r in ("coarse","fine")]
    data = [run for name in PARTS for run in rows[name]["rows"].values()]
    return dict(comparisons=comparisons,matched={key:max(x[key] for x in gaps) for key in gaps[0]},
                change=max(x["change"] for x in data),
                errors={key:max(x[r][key] for x in data for r in ("fine","coarse"))
                        for key in ("energy_error","momentum_error")},flags=flags)


if __name__=="__main__":
    run("observer-geometry",(*PARTS,"tests"),FILES,evaluate,review)
