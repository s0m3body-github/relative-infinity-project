"""New starts with frozen ramps or a temporary sequence of mechanical contacts."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import tempfile

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...impact.assess import binary
from ..measure import unpack
from .crossing import Track, along, timed, project, interpret
from .releases import D, ARCHIVE, inputs, counts, matrix, original
from .temporary import Sections, response, train

PRIMARY=[f"64_{l}_{a}" for l,a in product(range(843,1084,16),(-65,-55,55,65))]
FINE=[f"96_{l}_{a}" for l,a in product(range(843,1084,64),(-65,-55,55,65))]
REPEAT=["training","mesh","reserved","quiet","reset","extra"]
PARTS=["tests","calibration",*PRIMARY,*FINE,*REPEAT]
FILES=[*ARCHIVE,*(D/f for f in ("__init__.py","return-plan.md","scale-push.json","crossing.py",
                               "releases.py","temporary.py","test_return.py")),
       *(D.parent/f for f in ("memory.cpp","work.cpp","measure.py")),
       *(D.parents[1]/"link"/f for f in ("age.cpp","contact.cpp","link.cpp")),
       D.parents[1]/"impact/assess.py","rip_queue/studies/present-return.json",
       "rip_queue/recipes/present-return-run.json","rip_queue/recipes/present-return-score.json"]


def fresh(part):
    grid,l,a=part.split("_")
    lib=(D.parent/"memory.cpp").read_text().split("int main(")[0]
    lib=lib.replace('"../link/age.cpp"','"'+str((D.parents[1]/"link/age.cpp").resolve())+'"')
    driver=(D.parent/"work.cpp").read_text()
    if driver.count("Experiment lab(64,")!=1:
        raise ValueError("unexpected driver")
    root=Path("build/impact")
    root.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        path=Path(tmp).resolve()/"flight.cpp"
        path.write_text(lib+driver.replace("Experiment lab(64,",f"Experiment lab({grid},"))
        lines=binary(path,[l,a]).splitlines()
    ends=[i+1 for i,line in enumerate(lines) if line.startswith("M ")]
    if len(ends)!=2 or ends[-1]!=len(lines):
        raise ValueError("missing release")
    return [unpack(lines[:ends[0]]),unpack(lines[ends[0]:])]


@lru_cache(maxsize=16)
def trained(m=4,tau=4.,order=32):
    keys,x,_=inputs("training")
    if len(keys)!=68:
        raise ValueError("incomplete calibration")
    return train(np.rint(x),np.tile([1.,-1.],len(keys)),m,tau,order)


def shoot(x,t,tau,offset,flags,control=False):
    n=max(96,int(tau*64),len(t.matrices)*64 if isinstance(t,Sections) else 0)
    a=along(x,t,tau,n)
    b=along(x,t,tau,n*2)
    c=timed(x,t,tau,n*2)
    y=interpret(project(b))
    err=float(max(max(abs(a.work-b.work)),max(abs(b.work-c.work))))
    defect=float(max(max(abs(b.defect)),max(abs(c.defect))))
    if max(err,defect)>.01 or np.any(y!=interpret(project(c))):
        flags.append("numerics")
    result=dict(score=counts(y),work=b.work.tolist(),time=b.time.tolist(),discrepancy=err,
                defect=defect,minimum=float(min(b.minimum)),
                pooled=counts(interpret(np.rint(b.work+offset))))
    if control:
        rigid=timed(x,t,tau,n*2,react=False)
        # Work an external driver would have to extract to keep its velocity fixed.
        virtual=-rigid.defect
        result.update(imposed=counts(interpret(np.rint(virtual))),
                      imposed_work=virtual.tolist(),unloaded=float(max(abs(rigid.work))),
                      state_change=float(np.min(np.linalg.norm(b.state-x,axis=1))))
    return result


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_return")
    flags=[]
    if part=="calibration":
        w={}
        for m,t in ((4,4),(1,4),(2,4),(8,4),(4,2),(4,8)):
            a=trained(m,t)
            if not np.array_equal(a,trained(m,t,48)):
                flags.append(["quadrature",m,t])
            w[f"{m}_{t}"]=np.rint(a*65536).astype(int).tolist()
        return dict(flags=flags,weights=w)
    out=dict(flags=flags)
    if part in REPEAT:
        out["keys"],x,offset=inputs(part)
    else:
        f=out["flight"]=fresh(part)
        x=np.array([s["release"] for s in f])*1e5
        offset=np.array([s["reservoir"] for s in f])*1e10
        if max(max(s["drift"]) for s in f)>=.005:
            flags.append("flight")
    if part=="reset" and not np.array_equal(x[::2],x[1::2]):
        flags.append("complete replacement")
    a=trained()
    out["weights"]=np.rint(a*65536).astype(int).tolist()
    abrupt=original(x,matrix("full"))
    out["abrupt"]=dict(work=abrupt.tolist(),score=counts(interpret(np.rint(abrupt))))
    for name,family,t in (("fast","full",1/16),("blocks","blocks",1/16),("unit","full",1)):
        out[name]=shoot(x,Track("cubic",matrix(family)),t,offset,flags)
    out["sections"]=shoot(x,Sections(a),4.,offset,flags,True)
    out["backwards"]=shoot(x,Sections(a[::-1]),4.,offset,flags)
    if part=="reset":
        for name in ("fast","blocks","unit","sections","backwards"):
            if out[name]["work"][::2]!=out[name]["work"][1::2]:
                flags.append(["reset",name])
    return out


def collect(rows,parts):
    summary={}
    for m in ("abrupt","fast","blocks","unit","sections","backwards"):
        w=np.array([v for p in parts for v in rows[p][m]["work"]])
        y=interpret(np.rint(w))
        bad=[[parts[j//2],j%2,float(w[j])] for j in range(len(w)) if y[j]!=j%2]
        summary[m]=dict(score=counts(y),misses=bad)
    return summary


def controls(x,offset,flags):
    out={}
    a=trained()
    for m in (1,2,8):
        out[str(m)]=shoot(x,Sections(trained(m,4)),4.,offset,flags)
    for t in (2,8):
        out[f"time{t}"]=shoot(x,Sections(trained(4,t)),float(t),offset,flags)
    for key,rate,scale in (("slow",.95,1.),("fast",1.05,1.),("half",1.,.5),("double",1.,2.)):
        out[key]=shoot(x,Sections(a*scale),4/rate,offset,flags)
    h=.0001
    pos=along(x,Sections(h*a),4.,1024)
    neg=along(x,Sections(-h*a),4.,1024)
    linear=response(x,a,4.)
    error=float(max(abs((pos.work-neg.work)/(2*h)-linear)))
    if error>.001:
        flags.append("first variation")
    return out,dict(error=error,score=counts(interpret(np.rint(linear))))


def review(rows):
    flags=[]
    weight=rows["calibration"]["weights"]["4_4"]
    if any(rows[p]["weights"]!=weight for p in PRIMARY+FINE+REPEAT):
        raise ValueError("changed calibration")
    main=collect(rows,PRIMARY)
    if main["fast"]["score"][0]<120:
        flags.append("short transfer")
    n=main["sections"]["score"][0]
    if n<112 or n<=main["backwards"]["score"][0]:
        flags.append("temporary springs")
    state=[s for p in PRIMARY for s in rows[p]["flight"]]
    x=np.array([s["release"] for s in state])*1e5
    offset=np.array([s["reservoir"] for s in state])*1e10
    extra,first=controls(x,offset,flags)
    checks=[rows[p][m] for p in PRIMARY+FINE+REPEAT
            for m in ("fast","blocks","unit","sections","backwards")]+list(extra.values())
    impos=np.array([z for p in PRIMARY for z in rows[p]["sections"]["imposed_work"]])
    fixed=np.array([z for p in PRIMARY for z in rows[p]["sections"]["work"]])
    return dict(flags=flags,tests=rows["tests"]["tests"],primary=main,fine=collect(rows,FINE),
                same=collect(rows,[p.replace("96_","64_",1) for p in FINE]),extra=extra,first=first,
                imposed=counts(interpret(np.rint(impos))),work_shift=float(max(abs(fixed-impos))),
                score_change=int(sum(interpret(np.rint(impos))!=interpret(np.rint(fixed)))),
                discrepancy=max(r["discrepancy"] for r in checks),defect=max(r["defect"] for r in checks),
                minimum=min(r["minimum"] for r in checks),
                drift=[max(s["drift"][j] for s in state) for j in range(3)])


if __name__=="__main__":
    run("present-return",PARTS,FILES,evaluate,review)
