"""Audit the archived table against fresh terminal histories, including negative decisions."""
from fractions import Fraction
from itertools import combinations
import json
from math import cos, sin, sqrt, pi
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from rip_queue.data import sha
from ..reflector.batch import run, tests
from . import tandem, writer_code, writer_window, isolation_ode

HERE = Path(__file__).parent
FILES = writer_code.FILES+writer_window.FILES+[HERE/f for f in (
    "writer_code.py","writer_window.py","test_writer_check.py","observer-writer-code.json",
    "writer-check-protocol.md","writer-check-push.json")]
PARTS = ["tests","sources","incompatible"]+[f"row-{i}-{s}" for i in range(15) for s in range(6)]


def read(name):
    return json.loads((HERE/f"observer-{name}.json").read_bytes())


def witnesses(patterns):
    # Work in descending remaining horizon. Keep a demand only if every
    # already retained, longer demand disagrees with it by the earlier deadline.
    chosen = []
    for k in range(len(patterns[0])):
        for z in patterns:
            if all(w[:len(z)-k]!=z[k:] for w in chosen):
                chosen.append(z[k:])
    return chosen


def incompatibility():
    rows = {}
    flags = []
    table = read("writer-code")["results"]["table"]["tables"]
    for h,v in read("writer-window")["audit"]["calibration"].items():
        patterns = v["patterns"]
        kept = witnesses(patterns)
        assert all(any(w.startswith(z[i:]) for w in kept) for z in patterns for i in range(len(z)))
        pairs = 0
        for a,b in combinations(kept,2):
            assert any(i!=j for i,j in zip(a,b))
            pairs += 1
        rows[h] = dict(states=len(kept),pairs=pairs)
        if len(kept)!=table[h]["states"]:
            flags.append(h)
    return dict(counts=rows,flags=flags)


def sources():
    digests = {}
    for key in ("writer","writer-bounds","common-power","tandem","writer-window","writer-code"):
        d = read(key)
        if d["flags"]:
            raise ValueError(key)
        for file,expected in d["sources"].items():
            if sha(Path(file))!=expected:
                raise ValueError(file)
            digests[file] = expected
    return dict(digests=digests,flags=[])


def prepare(n,w):
    # Apply one exact complete contact per unit-speed writer, no period reduction.
    a,b = 1.,0.
    c,s = cos(pi*w/9),sin(pi*w/9)
    for _ in range(n):
        a,b = c*a-s*b,s*a+c*b
    # Move the time origin to eight units before export. Common free phase removed.
    x = np.array([0.,-8.,12.,13.+64./3,13.-64./3,22.])
    p = np.array([0.,1.,0.,-1/3,1/3,0.])
    mass = np.array([10.,1.,1.,1.,1.,1.])
    z = np.zeros((6,4),complex)
    z[0,:2] = a,b
    z[1,0] = -1.
    z[2,:2] = (-sqrt(255.)+1j)/16*np.array([cos(pi/45),sin(pi/45)])
    z[3,3] = sqrt(2)
    e = np.array([[4,1,0,0],[4,2,1,0],[4,2,3,2],[4,4,2,2],[3,4,5,2]])
    return x,p,mass,z,e


def trial(n,w):
    x,p,m,z,e = prepare(n,w)
    initial = np.column_stack((x,p,z))
    result = solve_ivp(isolation_ode.rhs,(0.,160.),initial.ravel(),args=(m,e),
                       t_eval=[12.,30.,72.,128.,160.],method="DOP853",
                       rtol=2.e-13,atol=2.e-15,max_step=.08)
    if not result.success:
        raise ArithmeticError(result.message)
    y = result.y.T.reshape((-1,6,6))
    # External diagnostics begin here.
    budget = tandem.budget(initial,m,e)
    residual = np.max(np.abs([tandem.budget(f,m,e)-budget for f in y]),axis=0)
    transfer,d = tandem.writer.calculation(n,w)
    action = float(abs(y[2,4,5])**2)
    velocity = float(y[-1,5,1].real)
    late = y[3:]
    values = dict(energy=residual[0],momentum=residual[1],action=residual[2],
                  memory=max(np.max(abs(y[0,1,2:4]-z[0,:2])),np.max(abs(y[:,0,2:4]-[1,0]))),
                  displacement=np.max(abs(y[1:,2,0]-12-d)),collector=abs(action-transfer),
                  speed=np.max(abs(late[:,5,1]-(1/3 if transfer>1/24 else 0.))))
    limits = dict(energy=2.e-5,momentum=1.e-8,action=1.e-8,memory=1.e-6,displacement=1.e-5,
                  collector=1.e-5,speed=1.e-5)
    flags = [key for key,v in values.items() if not v<limits[key]]
    separation = late[:,5,:2].real-late[:,4,:2].real
    if np.min(abs(separation[:,0]))<=1 or np.min(np.prod(separation,axis=1))<=0:
        flags.append("separation")
    return dict(n=n,decision=int(velocity>.25),velocity=velocity,collector=action,
                errors={k:float(v) for k,v in values.items()},flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_writer_check")
    if part=="sources":
        return sources()
    if part=="incompatible":
        return incompatibility()
    _,i,j = part.split("-")
    record = read("writer-code")["results"][f"ode-{i}"]["levels"][0]
    w = float(Fraction(record["gain"]))
    data = [trial(n,w) for n in range(int(j),109,6)]
    return dict(w=w,actions=data,flags=[v["n"] for v in data if v["flags"]])


def review(rows):
    source = read("writer-code")["results"]
    table = source["table"]["tables"]["108"]
    peaks = {}
    summary = []
    closest = (1.,None,None)
    flags = []
    for j in range(15):
        v = source[f"ode-{j}"]["levels"][0]["velocities"]
        state = table["starts"][writer_code.decode(v)]
        runs = sorted((t for k in range(6) for t in rows[f"row-{j}-{k}"]["actions"]),key=lambda t:t["n"])
        if [z["n"] for z in runs]!=list(range(109)):
            raise ValueError("coverage")
        matches = 0
        for z in runs:
            if z["decision"]==int(table["output"][state]):
                matches += 1
            else:
                flags.append([j,z["n"]])
            state = table["successor"][state]
            for key,err in z["errors"].items():
                peaks[key] = max(peaks.get(key,0),err)
            closest = min(closest,(abs(z["collector"]-1/24),j,z["n"]))
        summary.append(matches)
    return dict(correct=summary,total=sum(summary),closest=closest,peaks=peaks,flags=flags)


if __name__=="__main__":
    run("observer-writer-check",PARTS,FILES,evaluate,review)
