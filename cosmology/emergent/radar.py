"""Read the same autonomous evolution at material-cycle and diagnostic times."""
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import carrier as c

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
NAME = "recurring-cosmos-radar-run"
RECIPE = ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(HERE/k) for k in ("carrier.py","test_carrier.py","protocol.md",
                                    "verify.py","checks.json","radar.py")}
SOURCES.update(recipe=sha(RECIPE),motion=sha(Path(c.motion.__file__)))
CHECKS = json.loads((HERE/"checks.json").read_bytes())
DURATION = 240
LABELS = ["line","interval","growth","curvature","last_line","late_curvature","relative"]
LOAD = {"off":0.,"weak":.05,"mid":.5,"strong":2.}


def snapshot(s):
    m0 = len(s.x)//2
    phi = float(s.phi[m0])
    mass,g = 1+phi,1+s.eta*phi
    qs = c.charge(s)
    bodies = []
    for z,q in zip(s.z,qs):
        angle = q*g/4.
        if not 0<angle<np.pi/2:
            raise ValueError("outside clock branch")
        frozen = c.profile(s.x,q/4,mass,g)
        rho = np.sum(abs(z)**2,axis=0)
        bodies.append(dict(width=float(q/rho[m0]),
            tail=float(rho[abs(s.x)>c.LENGTH/3].sum()/rho.sum()),
            overlap=c.motion.overlap(z,frozen),angle=float(angle),
            predicted=float(mass*np.cos(angle)),q=float(q)))
    u,v,pressure = c.energy(s)
    return dict(phi=phi,matter=u,field=v,stress=pressure,bodies=bodies)


def vector(row):
    head = row["first"]
    return [head[0]["line"]-1.,head[0]["interval"]-1.,head[2]["radar"]/head[0]["radar"]-1.,
            row["curvature"],row["last"][-1]["line"]-1.,row["late_curvature"],row["relative"]]


def trial(key):
    pair,mode,eta,load,res = key.split("_")
    n = int(res)
    s = c.initial(n,pair,mode,float(eta),LOAD[load])
    m0 = len(s.x)//2
    t = np.arange(4*DURATION+1)*.25
    signal = np.empty((2,len(t)),dtype=complex)
    snapshots = []
    low = 1.
    for i in range(len(t)):
        if i:
            c.advance(s,n//4)
        signal[:,i] = s.z[:,:,m0].sum(axis=1)
        low = min(low,1.+float(s.phi.min()))
        if i%48==0:
            snapshots.append(snapshot(s))
    if low<=0 or np.min(abs(signal))<1.e-6:
        raise ArithmeticError("lost carrier")
    raw = np.angle(signal)
    phase = -np.unwrap(raw,axis=1)
    phase -= phase[:,0,None].copy()
    f = np.gradient(phase,t,axis=1,edge_order=2)
    if np.max(abs(np.diff(phase,axis=1)))>np.pi/2:
        raise ArithmeticError("ambiguous phase")
    for j,row in enumerate(snapshots):
        row["t"] = j*12
        for i,b in enumerate(row["bodies"]):
            b["omega"] = float(f[i,j*48])
    records = [c.receiver(t[::k],phase[:,::k],c.LENGTH) for k in (1,2)]
    measured = vector(records[0])
    sample = [abs(x-y) for x,y in zip(measured,vector(records[1]))]
    start = snapshots[0]
    energy = [r["field"]+r["matter"]-start["field"]-start["matter"] for r in snapshots]
    bodies = [b for r in snapshots for b in r["bodies"]]
    charge = max(abs(b["q"]-base["q"]) for r in snapshots
                 for b,base in zip(r["bodies"],start["bodies"]))
    summary = dict(charge=charge,energy=max(energy,key=abs),min_mass=low,
        overlap=min(b["overlap"] for b in bodies),tail=max(b["tail"] for b in bodies),
        frequency_error=max(abs(b["omega"]-b["predicted"]) for b in bodies),
        sample=sample,values=measured,mid_width=snapshots[8]["bodies"][0]["width"]/start["bodies"][0]["width"],
        mid_work=snapshots[8]["matter"]-start["matter"])
    return dict(summary=summary,receiver=records[0],snapshots=snapshots)


def summarize():
    if not CHECKS["ok"] or any(SOURCES[k]!=v for k,v in CHECKS["sources"].items()):
        raise ValueError("unverified local rule")
    data,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    groups,flags,warnings,early = {},[],[],[]
    for key in GRID["part"]:
        branch,n = key.rsplit("_",1)
        row = data[key,]["row"]
        x = row["summary"]
        if x["charge"]>1.e-9:
            flags.append(key)
        if x["tail"]>.01 or x["overlap"]<.99:
            warnings.append(key)
        results = groups.setdefault(branch,{})
        results[n] = row if n=="96" else x
    for name,rows in groups.items():
        coarse,mid,fine = rows["24"],rows["48"],rows["96"]["summary"]
        delta = [abs(v-w) for v,w in zip(fine["values"],mid["values"])]
        margin = [v-4*(d+s)-1.e-9 for v,d,s in zip(fine["values"],delta,fine["sample"])]
        rows["mesh_change"] = delta
        rows["margin"] = margin
        if min(margin[:4])>0:
            early.append(name)
    return dict(inputs=inputs,sources=SOURCES,labels=LABELS,flags=flags,warnings=warnings,early=early,
        groups=groups,max_charge=max(abs(x["96"]["summary"]["charge"]) for x in groups.values()),
        max_energy=max(abs(x["96"]["summary"]["energy"]) for x in groups.values()))


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summarize()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
