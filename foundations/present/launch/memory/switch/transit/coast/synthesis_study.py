"""Synthesize a timing derivative with one repeated interaction and signed delayed marks."""
import json
from math import pi

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ....decision import rotate
from ...crossing import E0
from ...releases import inputs, original
from ..internal import Contact, residual
from ..veto.risk import score
from ..veto.veto_study import GRID, FINE
from .approach import H, settle
from .coast_study import FILES as ORIGINAL, HERE, VETO
from .passage import contacts
from .synthesis import N, design, readings

FILES=[*ORIGINAL,*(HERE/f for f in ("synthesis-plan.md","synthesis-push.json","coast_study.py",
                                    "test_synthesis.py","synthesis.py")),
       "rip_queue/studies/present-synthesis.json","rip_queue/recipes/present-synthesis-run.json",
       "rip_queue/recipes/present-synthesis-score.json"]
MESH=[f"mesh{p}" for p in (16,32,48,64,80,96,128)]
SILENT=[f"quiet{i}" for i in range(3)]
RESET=[f"reset{i}" for i in range(6)]
PARTS=["tests","shape","weak",*MESH,*SILENT,*RESET,*GRID,*FINE]
NAMES=("primary","ordinary","unboosted","detuned")


def geometry():
    flags=[]
    forms=contacts()
    a=forms["full"]
    def shifted(time):
        r=rotate(np.eye(16),time)
        return r@a@r.T
    modes=np.arange(-N,N+1)
    out={}
    for name,h,target in (("plus",H,forms["early"]),("minus",-H,-forms["late"])):
        waits,w,gain=design(N,h)
        b=h/4
        matrix=np.exp(.25j*modes[:,None]*waits[None,:])
        exact=1+1j*b*modes
        error=float(max(abs(matrix@w-exact)))
        fit=np.linalg.solve(matrix[1:],exact[1:])
        unique=float(max(abs(w-fit)))
        extremal=np.cos(N*waits/4-np.arctan(N*b))
        delta=float(max(abs(extremal-np.sign(w))))
        recovered=np.zeros_like(a)
        for t,c in zip(waits,w,strict=True):
            recovered+=c*shifted(t)
        errors=[float(np.linalg.norm(x-target)) for x in
                (recovered,w[0]*shifted(waits[0]),shifted(h))]
        if max(error,unique,delta,errors[0],abs(sum(abs(w))-gain))>1.e-10:
            flags.append(name)
        out[name]=dict(waits=waits.tolist(),weights=w.tolist(),moments=error,
                       uniqueness=unique,extremum=delta,errors=errors)
    fourier=np.fft.fft([shifted(8*pi*j/64) for j in range(64)],axis=0)/64
    spectrum=np.linalg.norm(fourier[:N+1],axis=(1,2))
    t=Contact(gain*a)
    bound=t.bounds()["gradient"]
    err=residual(t,gain*a)
    if bound>=32 or err>1.e-9 or min(spectrum)<1.e-12:
        flags.append("support or stiffness")
    minimum=float(min(abs(w))/gain)
    return dict(flags=flags,channels=out,gain=gain,spectrum=spectrum.tolist(),
                fractions=[minimum,float(max(abs(w))/gain)],smallest_reserve=minimum*E0/2,
                longest=float(max(waits)),fastest=float(pi/min(out["plus"]["waits"])),
                support=4*E0,bound=bound,residual=err)


def archived(part):
    pair=json.loads((VETO/"veto.json").read_text())["results"][part]
    x=np.array([v["release"] for v in pair["flight"]])*1.e5
    old=pair["readings"]["centre"]
    return x,[[u,-v] for u,v in zip(old["early"],old["late"],strict=True)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_synthesis")
    if part=="shape":
        return geometry()
    target=None
    if part=="weak":
        x0=archived("64_1709_72")[0][0]
        ratio=np.array([1.,.5,.25])
        x=ratio[:,None]*x0
    elif part in GRID or part in FINE:
        x,target=archived(part)
    else:
        group="mesh" if part in MESH else part[:-1]
        keys,states,_=inputs(group)
        i=keys.index(part[4:]+"_75") if part in MESH else int(part[-1])
        x=states[2*i:2*i+2]
    result=readings(x)
    if target is not None:
        result["target"]=target
    if part=="weak":
        forms=contacts()
        leading=np.array([original(x,forms["early"]),-original(x,forms["late"])]).T/2
        actual=np.array([y["raw"] for y in result["readings"]["primary"]])
        error=np.max(abs(actual-leading),axis=1)/ratio**2
        result["errors"]=error.tolist()
        if not np.all(np.diff(error)<0):
            result["flags"].append("weak limit")
    if part in RESET and any(r[0]!=r[1] for r in result["readings"].values()):
        result["flags"].append("replacement")
    return result


def compare(rows,keys):
    target=[y for k in keys for y in rows[k]["target"]]
    decisions=[settle(a,b,0.,0.,False) for a,b in target]
    words=[list(map(round,z)) for z in target]
    result=dict(target=score(decisions))
    for name in NAMES:
        records=[r for k in keys for r in rows[k]["readings"][name]]
        labels=[r["answer"] for r in records]
        digital=[r["digital"] for r in records]
        peak=np.max(abs(np.array([r["raw"] for r in records])-target),axis=1)
        result[name]=dict(score=score(labels),digital=score(digital),
                          changed=[i for i,v in enumerate(labels) if v!=decisions[i]],
                          wrong=[i for i,v in enumerate(labels) if v and v!=(-1)**i],
                          words=[i for i,r in enumerate(records) if r["marks"]!=words[i]],
                          separate=[i for i,r in enumerate(records) if r["marks"]!=r["separate"]],
                          peak=float(max(peak)),peak_index=int(np.argmax(peak)),
                          ready=max(r["ready"] for r in records),hold=max(r["hold"] for r in records))
    return result


def review(rows):
    flags=[]
    scores={}
    for pitch,keys in (("64",GRID),("128",FINE)):
        d=scores[pitch]=compare(rows,keys)
        primary=d["primary"]
        if d["target"]!=[112,16,0,16]:
            flags.append(["baseline",pitch])
        if len(primary["changed"])>4 or len(primary["wrong"])>1:
            flags.append(["decisions",pitch])
        if primary["peak"]>=d["ordinary"]["peak"]:
            flags.append(["peak",pitch])
        if not primary["separate"]:
            flags.append(["rounding",pitch])
    controls={k:[r["answer"] for r in rows[k]["readings"]["primary"]]
              for k in MESH+SILENT+RESET}
    if any(v for k in SILENT for v in controls[k]):
        flags.append("silence")
    checks=[d for r in rows.values() for d in r.get("checks",{}).values()]
    return dict(flags=flags,scores=scores,tests=rows["tests"]["tests"],controls=controls,
                weak=rows["weak"]["errors"],limits=[max(d[k] for d in checks) for k in ("error","defect")],
                conflicts=sum(len(c["issues"])+len(c["individual"]) for c in checks))


if __name__=="__main__":
    run("present-synthesis",PARTS,FILES,evaluate,review)
