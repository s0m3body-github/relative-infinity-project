"""A new cohort and adverse checks of an inverse-designed position-only track."""
from itertools import product
from pathlib import Path
import tempfile

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...impact.assess import binary
from ..measure import unpack
from .crossing import E0, Track, along, timed, project, interpret
from .releases import D, ARCHIVE, inputs, counts, matrix, original
from .return_study import trained
from .temporary import Sections
from .spectrum import TURN, Profile, traceless, design, recover

GRID=[f"64_{l}_{a}" for l,a in product(range(1669,2150,32),(-73,-47,47,73))]
FINE=[f"128_{l}_{a}" for l,a in product((1701,2149),(-73,-47,47,73))]
CONTROL=["normal","projected","half","double","back","depleted",
         "speed95","speed99","speed101","speed105","quiet","reset","mesh","null"]
PARTS=["tests","linear",*GRID,*FINE,*CONTROL]
FILES=[*ARCHIVE,*(D/f for f in ("__init__.py","spectrum-plan.md","spectrum-push.json","crossing.py",
                               "releases.py","temporary.py","return_study.py","return.json",
                               "spectrum.py","test_spectrum.py","flight.cpp")),
       D.parent/"memory.cpp",D.parent/"measure.py",
       *(D.parents[1]/"link"/f for f in ("age.cpp","contact.cpp","link.cpp")),
       D.parents[1]/"impact/assess.py","rip_queue/studies/present-spectrum.json",
       "rip_queue/recipes/present-spectrum-run.json","rip_queue/recipes/present-spectrum-score.json"]


def fresh(part):
    lib=(D.parent/"memory.cpp").read_text().split("int main(")[0]
    lib=lib.replace('"../link/age.cpp"','"'+str((D.parents[1]/"link/age.cpp").resolve())+'"')
    root=Path("build/impact")
    root.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        path=Path(tmp).resolve()/"flight.cpp"
        path.write_text(lib+(D/"flight.cpp").read_text())
        lines=binary(path,part.split("_")).splitlines()
    ends=[i+1 for i,line in enumerate(lines) if line.startswith("M ")]
    if len(ends)!=2 or ends[-1]!=len(lines):
        raise ValueError("missing release")
    return [unpack(lines[:ends[0]]),unpack(lines[ends[0]:])]


def record(work):
    return dict(work=work.tolist(),score=counts(interpret(np.rint(work))))


def observe(x,t,tau,n,energy,flags):
    coarse=along(x,t,tau,n,energy=energy)
    a=along(x,t,tau,2*n,energy=energy)
    b=timed(x,t,tau,2*n,energy=energy)
    error=max(max(abs(a.work-b.work)),max(abs(a.work-coarse.work)))
    defect=max(max(abs(a.defect)),max(abs(b.defect)))
    if max(error,defect)>.01 or np.any(interpret(project(a))!=interpret(project(b))):
        flags.append("numerics")
    return dict(**record(a.work),time=a.time.tolist(),discrepancy=float(error),
                minimum=float(min(a.minimum)),defect=float(defect))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_spectrum")
    _,train,_=inputs("training")
    w=design(np.rint(train),np.tile([1.,-1.],len(train)//2))
    projected=traceless(matrix("full"))
    a=projected if part=="projected" else traceless(matrix("energy")) if part=="null" else w
    g={"half":.125,"double":.5}.get(part,.25)
    t=Profile(g*a,back=part=="back")
    rate=int(part[5:])/100 if part.startswith("speed") else 1.
    energy=E0/10 if part=="depleted" else E0
    flags=[]
    out=dict(flags=flags,limit=t.limit,weights=np.rint(w*4096).astype(int).tolist())
    if part=="linear":
        _,x,_=inputs("reserved")
        u=(-1)**np.arange(16)
        checks=[]
        for target in (w,projected):
            for back in (False,True):
                wanted=-target*u[:,None]*u[None,:] if back else target
                error=float(np.max(abs(recover(Profile(.25*target,back))-.25*wanted)))
                h=.0001
                pos=along(x,Profile(h*target,back),TURN,2048)
                neg=along(x,Profile(-h*target,back),TURN,2048)
                delta=float(max(abs((pos.work-neg.work)/(2*h)-original(x,wanted))))
                if error>1e-12 or delta>.001:
                    flags.append(["variation",back])
                checks.append([error,delta])
        out["checks"]=checks
        return out
    if part in CONTROL:
        out["keys"],x,offset=inputs(part if part in ("quiet","reset","mesh") else "reserved")
    else:
        f=out["flight"]=fresh(part)
        x=np.array([s["release"] for s in f])*1e5
        offset=np.array([s["reservoir"] for s in f])*1e10
        if max(max(s["drift"]) for s in f)>=.005:
            flags.append("flight")
        out["abrupt"]=record(original(x,matrix("full")))
        out["fast"]=observe(x,Track("cubic",matrix("full")),1/16,96,E0,flags)
        out["sections"]=observe(x,Sections(trained()),4.,256,E0,flags)
    out["contact"]=observe(x,t,TURN/rate,1024,energy,flags)
    out["linear"]=record(original(x,recover(t)))
    work=np.array(out["contact"]["work"])
    out["pooled"]=counts(interpret(np.rint(work+offset)))
    if part=="reset" and not np.array_equal(work[::2],work[1::2]):
        flags.append("replacement")
    if part=="null" and np.max(abs(work))>1.e-6:
        flags.append("null")
    return out


def scores(rows,parts):
    results={}
    for m in ("abrupt","fast","sections","linear","contact"):
        work=np.array([z for k in parts for z in rows[k][m]["work"]])
        y=interpret(np.rint(work))
        misses=[[parts[i//2],i%2,float(work[i])] for i in range(len(y)) if y[i]!=i%2]
        results[m]=dict(score=counts(y),misses=misses)
    return results


def review(rows):
    flags=[]
    if any(v["weights"]!=rows["linear"]["weights"] for k,v in rows.items() if k!="tests"):
        raise ValueError("changed weights")
    summary=scores(rows,GRID)
    n=summary["contact"]["score"][0]
    if n<112 or n<=summary["sections"]["score"][0]:
        flags.append("spectrum forecast")
    runs=[v[m] for v in rows.values() for m in ("contact","fast","sections") if m in v]
    known=rows["mesh"]
    return dict(flags=flags,tests=rows["tests"]["tests"],primary=summary,fine=scores(rows,FINE),
                same=scores(rows,[p.replace("128_","64_",1) for p in FINE]),
                control={k:rows[k]["contact"]["score"] for k in CONTROL if k!="reset"},
                mesh=[known["contact"]["work"][2*known["keys"].index(f"{n}_75")]
                      for n in (16,32,48,64,80,96,128)],
                bound=max(v["limit"] for k,v in rows.items() if k!="tests"),
                error=max(v["discrepancy"] for v in runs),defect=max(v["defect"] for v in runs),
                minimum=min(v["minimum"] for v in runs))


if __name__=="__main__":
    run("present-spectrum",PARTS,FILES,evaluate,review)
