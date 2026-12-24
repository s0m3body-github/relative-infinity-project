"""Enclose positive and complex velocity selection in the two Stanford clouds."""
from itertools import product
from math import asin, cos, erf, erfc, factorial, hypot, sqrt
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.five_dimensional_model.clock_and_fall.ring import phase


HERE = Path(__file__).parent
FILES = ("protocol.md","test_bounds.py","bounds.py")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(phase.HERE/k) for k in
    ("phase.py","records.py","fig2.csv","reference.csv")}|{
    k:sha(HERE.parent/k) for k in ("phase_results.json","closer.py","velocity.py")}
HEIGHTS = sorted({q.height for q in phase.readings()})[-2:]
TAU = (0,380,1000)
PROFILES = {"lo":(256,2,512),"hi":(768,4,1024)}
CHUNKS = 16
CHECKS = ("tests","timing","clock","original")
GRID = dict(part=[*CHECKS,*(f"{i}-{t}-{res}-{j}" for i,t,res,j in
                  product(range(2),TAU,PROFILES,range(CHUNKS)))])
S = phase.RECOIL_MASS*phase.G*phase.MASS/phase.HBAR


def phases(h,tau,v,n,ny,channel="upper"):
    """Raw near and far phases. Integration time starts at the splitter."""
    p = phase
    w,s,z,d = np.asarray(list(p.time_samples(h,n))).T
    t = np.array([x+p.T+tau for start in (-p.T,0.) for x,_ in
                  p.gauss4(start,start+p.T,n)])
    mid = z+dict(upper=1,wide=0,lower=-1)[channel]*s
    dz = s if channel=="wide" else s/13
    sy = p.gauss4(-p.HEIGHT/2,p.HEIGHT/2,ny)
    def potential(x):
        return sum(2*weight/(np.sqrt(p.INNER**2+(x-y)**2)+np.sqrt(p.OUTER**2+(x-y)**2))
                   for y,weight in sy)/p.HEIGHT
    def segment(vv):
        z = mid+vv[:,None]*t
        return np.array([-S*((potential(z+dz-l)-potential(z-dz-l))@w) for l in (0.,d)])
    v = np.asarray(v)
    return np.concatenate([segment(v[j:j+32]) for j in range(0,len(v),32)],axis=1)


def error(tau,n,ny,dv):
    """One raw angle, analytic truncation plus a separate floating-point allowance."""
    p = phase
    r,u = p.INNER/2,.003
    vmax = p.GRAVITY*(p.T+abs(p.APEX_DELAY))+30*p.RECOIL+.016
    assert u*(vmax+p.GRAVITY*u/2)<r
    g4 = factorial(4)**4/(9*factorial(8)**2)
    quad = 4*p.T*S/r*g4*((p.T/n/u)**8+(p.HEIGHT/ny/r)**8)
    b2 = S*4*p.RECOIL*p.T**2*2*((p.T+tau)**2+p.T**2/6)/(p.INNER*p.OUTER)**2
    return quad+b2*dv**2/8+1.e-10


def greedy(a,w,p,direction):
    order = np.argsort(direction*a)
    x,m = a[order],w[order]
    take = np.minimum(m,np.maximum(0.,p-(np.cumsum(m)-m)))
    return float(np.angle(take@np.exp(1j*x)))


class Envelope:
    def __init__(self,a,v,e):
        self.a,self.e = a,e
        self.i = len(v)//2
        self.mid = a[:,self.i]
        self.lo = np.minimum(a[:,:-1],a[:,1:])-e
        self.hi = np.maximum(a[:,:-1],a[:,1:])+e
        assert np.max(self.hi)-np.min(self.lo)<1 and np.max(np.abs(a))<1
        self.w = np.diff([erf(q/(sqrt(2)*.002))/2 for q in v])
        self.tail = erfc(v[-1]/(sqrt(2)*.002))+1.e-13
        self.proj = cos((np.max(self.hi)-np.min(self.lo))/2)
        worst = np.maximum(abs(self.lo-self.mid[:,None]),abs(self.hi-self.mid[:,None]))
        self.chord = worst@self.w+2*self.tail

    @staticmethod
    def combine(lo,hi):
        return [float(13*(lo[0]-hi[1])),float(13*(hi[0]-lo[1]))]

    def support(self,j):
        a = self.a[:,self.i-j:self.i+j+1]
        return self.combine(a.min(axis=1)-self.e,a.max(axis=1)+self.e)

    def positive(self,p):
        if not 1.e-8<=p<=1:
            raise ValueError("Invalid selected mass.")
        t = p-self.tail
        pad = asin(self.tail/(t*self.proj))
        return self.combine([greedy(a,self.w,t,1)-pad for a in self.lo],
                            [greedy(a,self.w,t,-1)+pad for a in self.hi])

    def complex_bound(self,c):
        if not 0<c<=1:
            raise ValueError("Invalid coherent response.")
        if self.chord.max()>=c:
            return [-200.,200.]
        radius = np.arcsin(self.chord/c)
        return self.combine(self.mid-radius,self.mid+radius)


def limit(fn,excluded):
    lo,hi = 1.e-8,1.
    if not excluded(fn(hi)):
        return dict(possible_through=1.,excluded_from=None)
    if excluded(fn(lo)):
        return dict(possible_through=None,excluded_from=lo)
    for _ in range(35):
        m = (lo+hi)/2
        if excluded(fn(m)):
            hi = m
        else:
            lo = m
    return dict(possible_through=lo,excluded_from=hi)


def repeats(height):
    rr = [r for r in phase.readings() if r.height==height]
    high = max(rr,key=lambda r:r.upper-2*r.upper_error)
    low = min(rr,key=lambda r:r.upper+2*r.upper_error)
    diff = high.upper-low.upper
    return dict(runs=[r._asdict() for r in rr],pair=[high.number,low.number],delta=diff,
                independent_pull=diff/hypot(high.upper_error,low.upper_error),
                gap=max(0.,diff-2*(high.upper_error+low.upper_error)))


def scan(a,v,e,row):
    env = Envelope(a,v,e)
    rep = repeats(row["height"])
    def target(y,se):
        return [y-2*hypot(se,row["local_position_se"]),y+2*hypot(se,row["local_position_se"])]
    def test(band=None):
        def excluded(b):
            if band is None:
                return b[1]-b[0]<rep["gap"]
            return b[0]>band[1] or b[1]<band[0]
        j = next((k for k in range(env.i+1) if not excluded(env.support(k))),env.i+1)
        return dict(band=band,last_excluded_mm_s=float(v[env.i+j-1]*1000) if j else None,
                    first_not_excluded_mm_s=float(v[env.i+j]*1000) if j<=env.i else None,
                    positive_fraction=limit(env.positive,excluded),
                    coherent_fraction=limit(env.complex_bound,excluded))
    for r in rep["runs"]:
        r["comparison"] = {m:dict(residual=row[m]-r["upper"],
                        combined_pull=(row[m]-r["upper"])/hypot(r["upper_error"],row[m+"_position_se"]))
                        for m in ("local","reference")}
        r["threshold"] = test(target(r["upper"],r["upper_error"]))
    return dict(nominal=row,pool=test(target(row["observed"],row["se"])),repeat=rep,
                diameter_test=test(),central_raw=env.mid.tolist(),raw_error=e,
                absolute_deviation=env.chord.tolist(),
                hard_mm_s={str(u):env.support(round(env.i*u/16)) for u in (0,1,2,3,4,6,8,12,16)},
                positive={str(p):env.positive(p) for p in (1.,.75,.5,.25,.1,.05,.01,.001)},
                complex={str(p):env.complex_bound(p) for p in (1.,.75,.5,.25,.1,.05,.01)})


def run(part):
    if part in CHECKS:
        from .. import closer
        if part=="original":
            return closer.old_records()
        if part!="tests":
            return closer.checks(part)
        names = [__package__+".test_bounds",__package__.rsplit(".",1)[0]+".test_velocity"]
        r = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
        return dict(ok=r.wasSuccessful(),tests=r.testsRun)
    i,t,res,j = part.split("-")
    n,ny,count = PROFILES[res]
    v = np.linspace(-.016,.016,count+1)
    size = count//CHUNKS
    u = v[int(j)*size:(int(j)+1)*size+1]
    return dict(angles=phases(HEIGHTS[int(i)],int(t)/1000,u,n,ny).tolist())


def score():
    data,ids = collect("world-selection-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:r["row"] for (k,),r in data.items()}
    checks = {k:rows[k] for k in CHECKS}
    flags = [k for k,r in checks.items() if not r.get("ok",True)]
    old = json.loads((HERE.parent/"phase_results.json").read_bytes())["standard"]
    assert old["runs"]==[r._asdict() for r in phase.readings()]
    result,refinement = {},{}
    for i,t in product(range(2),TAU):
        row, = [r for r in old["nominal"] if r["height"]==HEIGHTS[i] and r["channel"]=="upper"]
        tables = {}
        for res,(n,ny,count) in PROFILES.items():
            key = f"{i}-{t}-{res}"
            parts = [np.array(rows[f"{key}-{j}"]["angles"]) for j in range(CHUNKS)]
            assert all(np.max(abs(a[:,-1]-b[:,0]))<1.e-10 for a,b in zip(parts,parts[1:]))
            a = np.column_stack([parts[0],*(p[:,1:] for p in parts[1:])])
            assert a.shape==(2,count+1)
            tables[res] = a
            v = np.linspace(-.016,.016,count+1)
            err = error(t/1000,n,ny,.032/count)
            result[key] = scan(a,v,err,row)
            if res=="hi" and (abs(13*(a[0,count//2]-a[1,count//2])-row["local"])>1.e-8 or err>1.e-6):
                flags.append(key)
        refinement[f"{i}-{t}"] = float(np.max(abs(tables["lo"]-tables["hi"][:,::2])))
        if refinement[f"{i}-{t}"]>1.e-9:
            flags.append(f"{i}-{t}")
    return dict(inputs=ids,sources=SOURCES,grid=GRID,checks=checks,flags=flags,
                profiles=PROFILES,max_raw_change=refinement,results=result)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
