"""Which work forms and common launch errors can a single internal mode handle?"""
import json
from itertools import product

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..crossing import E0, Track
from ..releases import counts, matrix, original, inputs
from ..spectrum import traceless
from ..spectrum_study import fresh, observe as ramp
from .pointer import transit, observe
from .track import target
from .internal import Contact, direct, residual
from .transit_study import GRID as EARLIER, HERE, PRIOR, RATES, WIDE
from .deflection_study import FILES as ORIGINAL

AMP=(-74,-46,46,74)
GRID=[f"64_{l}_{a}" for l,a in product(range(1689,2170,32),AMP)]
FINE=[f"128_{l}_{a}" for l,a in product((1721,2169),AMP)]
SAME=[k.replace("128_","64_",1) for k in FINE]
CHECK=["quiet","reset","mesh","inactive"]
PARTS=["tests","shape",*GRID,*FINE,*PRIOR,*CHECK]
FILES=[*ORIGINAL,*(HERE/f for f in ("internal.py","test_internal.py","internal-plan.md",
                                  "internal-push.json","deflection_study.py","deflection.json")),
       "rip_queue/studies/present-internal.json","rip_queue/recipes/present-internal-run.json",
       "rip_queue/recipes/present-internal-score.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_internal")
    flags=[]
    w=matrix("full")/4
    if part=="shape":
        checks={}
        for name,a in (("primary",w),("one",4*w),("energy",matrix("energy")/4),
                       ("removed",traceless(w)),("earlier",target())):
            t=Contact(a)
            error=residual(t,a)
            bounds=t.bounds()
            if error>1.e-9 or bounds["gradient"]>=32:
                flags.append(name)
            checks[name]=dict(error=error,bound=bounds["gradient"],mean=t.mean.diagonal().tolist())
        return dict(flags=flags,checks=checks)
    out=dict(flags=flags)
    if part in PRIOR:
        i=int(part[-1])
        src=json.loads((HERE/"transit.json").read_text())["results"]
        keys=out["keys"]=EARLIER[i*8:i*8+8]
        x=np.array([v["release"] for k in keys for v in src[k]["flight"]])*1.e5
    elif part in CHECK:
        out["keys"],x,_=inputs("reserved" if part=="inactive" else part)
    else:
        f=out["flight"]=fresh(part)
        x=np.array([v["release"] for v in f])*1.e5
        if max(max(v["drift"]) for v in f)>=.005:
            flags.append("flight")
        out["fast"]=ramp(x,Track("cubic",4*w),1/16,96,E0,flags)
    out["linear"]=original(x,w).tolist()
    values=out["readings"]={}
    limits=[]
    def series(a,settings):
        t=Contact(a)
        if t.bounds()["gradient"]>=32:
            flags.append(["unverified",next(iter(settings))])
            return
        v,c,r=(np.repeat(z,len(x)) for z in zip(*settings.values(),strict=True))
        xs=np.tile(x,(len(settings),1))
        speed=np.hypot(v,r)
        angle=np.arctan2(r,v)
        low=transit(xs,t,1024,speed,angle)
        high=transit(xs,t,2048,speed,angle)
        two=direct(xs,t,2048,v,c,r)
        err=float(max(max(abs(high.kick-low.kick)),max(abs(high.kick-two.difference))))
        defect=float(max(max(abs(two.defect)),max(abs(high.defect))))
        drift=float(max(abs(two.p1+two.p2-2*E0*c)))
        limits.append([err,defect,drift])
        if max(err,defect)>.01 or drift>1.e-7:
            flags.append(["numerics",next(iter(settings))])
        for i,k in enumerate(settings):
            s=slice(i*len(x),(i+1)*len(x))
            if np.any(observe(high.kick[s])!=observe(two.difference[s])):
                flags.append(["sign",k])
            values[k]=dict(entry=list(settings[k]),left=two.p1[s].tolist(),right=two.p2[s].tolist(),
                           kinetic1=two.energy1[s].tolist(),kinetic2=two.energy2[s].tolist(),
                           reduced=high.kick[s].tolist())
    many=part in GRID+PRIOR
    rates=WIDE if many else RATES if part in FINE else (100,)
    settings={str(k):(k/100,0.,0.) for k in rates}
    if many:
        for i in (-1,1):
            h=i*.0001
            settings[f"common{i}"]=(1.,h,0.)
            settings[f"relative{i}"]=(1.,0.,h)
            settings[f"tilt{i}"]=(np.cos(h),np.sin(h),0.)
    series(w,settings)
    def value(k):
        return np.array(values[k]["left"])-values[k]["right"]
    y=value("100")
    if many:
        out["boost"]=max(float(max(abs(y-value(f"common{i}")))) for i in (-1,1))
        if out["boost"]>1.e-7:
            flags.append("boost")
        series(traceless(w),{"removed":(1.,0.,0.)})
        series(target(),{"earlier":(1.,0.,0.)})
        series(4*w,{f"one{k}":(k/100,0.,0.) for k in RATES})
        series(matrix("energy")/4,{"energy":(1.,0.,0.)})
    if part=="reset" and not np.array_equal(y[::2],y[1::2]):
        flags.append("reset")
    if part=="inactive":
        series(np.zeros_like(w),{"zero":(1.,0.,0.)})
        if any(value("zero")):
            flags.append("inactive")
        g=1.e-4
        series(g*w,{"weak":(1.,0.,0.)})
        out["variation"]=float(max(abs(value("weak")/g-out["linear"])))
        if out["variation"]>.001:
            flags.append("variation")
    out["limits"]=[max(z) for z in zip(*limits)]
    return out


def scores(rows,keys):
    samples=[rows[k] for k in keys]
    def collect(m):
        return np.concatenate([r[m] for r in samples])
    result=dict(linear=counts(observe(collect("linear"))))
    if "fast" in samples[0]:
        result["fast"]=counts(observe(np.concatenate([r["fast"]["work"] for r in samples])))
    series={}
    for name in samples[0]["readings"]:
        z=[r["readings"][name] for r in samples]
        series[name]=np.concatenate([v["left"] for v in z])-np.concatenate([v["right"] for v in z])
        result[name]=counts(observe(series[name]))
    result["departure"]=float(max(abs(series["100"]-collect("linear"))))
    if "101" in series:
        result["all"]=int(np.sum(np.logical_and.reduce(
            [observe(series[str(k)])==np.arange(len(series[str(k)]))%2 for k in RATES])))
    return result


def review(rows):
    flags=[]
    fresh=scores(rows,GRID)
    if fresh["100"][0]<120 or min(fresh["99"][0],fresh["101"][0])<116:
        flags.append("internal forecast")
    if fresh["100"][0]<=fresh["removed"][0]:
        flags.append("trace forecast")
    known=rows["mesh"]
    m=known["readings"]["100"]
    mesh=np.array(m["left"])-m["right"]
    trials=GRID+PRIOR+CHECK+FINE
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=fresh,prior=scores(rows,PRIOR),
                same=scores(rows,SAME),fine=scores(rows,FINE),
                mesh=[float(mesh[known["keys"].index(f"{n}_75")*2])
                      for n in (16,32,48,64,80,96,128)],
                control={k:scores(rows,[k]) for k in CHECK if k!="mesh"},
                boost=max(rows[k]["boost"] for k in GRID+PRIOR),
                limits=[max(rows[k]["limits"][i] for k in trials) for i in range(3)])


if __name__=="__main__":
    run("present-internal",PARTS,FILES,evaluate,review)
