"""One physical writer loads all stations. Only the audit uses catalogue labels."""
from fractions import Fraction as F
from functools import lru_cache
from math import atan, exp, log, pi, sin, sqrt
import numpy as np
from ..reflector.batch import run, tests
from . import catalogue, barrier, tandem

HERE = catalogue.HERE
FILES = barrier.FILES+[HERE/f for f in ("barrier.py","test_deadline.py",
    "deadline-protocol.md","deadline-push.json","observer-catalogue.json","observer-barrier.json")]
SIZES = tuple(catalogue.PREDICTIONS)
CASES = [f"{q}-{s}" for q in SIZES for s in ("low","high")]+["1024-off"]
PARTS = (["tests","tie"]+[f"table-{q}" for q in SIZES]
         +[f"{a}-{b}" for a in ("flow","ode") for b in CASES])
TIMES = np.array([6,10,12,16,20,22,25,30,40,50])


@lru_cache(None)
def config(q):
    gains = tuple(sorted(18*x for x in catalogue.slopes(q)))
    cuts = tuple((a+b)/2 for a,b in zip(gains,gains[1:]))
    gap,j = min((b-a,j) for j,(a,b) in enumerate(zip(gains,gains[1:])))
    return gains,cuts,gap,j


def speed(g):
    return sqrt(8/3)*sin(pi*float(g)/6)


def prob(g):
    return sin(pi*float(g)/6)**2


def transit(g,w):
    delta = sin(pi*float(w-g)/6)*sin(pi*float(w+g)/6)
    return float(barrier.duration(speed(g),delta/prob(g)))


def critical(v,t):
    r = 4*atan(exp(-pi*v*t/2))/pi
    return r,v*(1-sin(pi*r/2))/2


def sample(q,side):
    gs,_,gap,j = config(q)
    if side.startswith("tie-"):
        return gs[j]+gap/2 if side=="tie-low" else gs[j+1]-gap/2
    return gs[j]+gap/4 if side=="low" else gs[j+1]-gap/4


def table(q):
    gains,cuts,gap,index = config(q)
    scans = []
    flags = []
    for j,g in enumerate(cuts):
        a,b = gains[j:j+2]
        lo,hi = a+gap/4,b-gap/4
        times = [transit(g,w) for w in (a,lo,hi,b)]
        if not (a<lo<g<hi<b and times[0]<times[1] and times[3]<times[2]):
            flags.append([j,"order"])
        if not .1<.4<speed(g)-.1 or max(times)>=30.:
            flags.append([j,"deadline or noise"])
        scans.append([j,*times,(prob(hi)-prob(lo))/2])
    worst,j = max((max(z[2:4]),z[0]) for z in scans)
    vs = [speed(g) for g in cuts]
    return dict(thresholds=len(cuts),bodies=2*len(gains)-1,gap=str(gap),
                worst=worst,critical_index=j,closest_index=index,scans=scans,
                coefficients=[2*log(q)/(pi*speed(g)/2) for g in (F(99,100),cuts[j])],
                centered=worst-4*log(q)/(pi*speed(F(99,100))),min_velocity=min(vs),
                analog_radius=min(z[-1] for z in scans),
                kinetic=.5+sum(v*v/2 for v in vs),momentum=1+sum(vs),flags=flags)


def prepare(q,side):
    gains,cuts,_,_ = config(q)
    m = np.ones(2*len(gains)-1)
    x,p = np.zeros(len(m)),np.zeros(len(m))
    z = np.zeros((len(m),4),complex)
    p[0],z[0,0] = 1.,sqrt(float(sample(q,side)))
    edges = []
    for j,g in enumerate(cuts):
        k,v = 2*j+1,speed(g)
        x[k],x[k+1],p[k+1] = 4.,3.-10*v,v
        z[k,0] = 1.
        if side!="off":
            edges.append((1,k,0,0))
        edges.append((3,k,k+1,0))
    return x,p,m,z,np.array(edges,dtype=np.int64)


def tie():
    q = 1024
    a,b = [prepare(q,"tie-"+u) for u in ("low","high")]
    gs,cuts,gap,j = config(q)
    identical = all(np.array_equal(x,y) for x,y in zip(a,b))
    return dict(gains=list(map(str,gs[j:j+2])),sample=str(cuts[j]),identical=identical,
                critical=[critical(speed(cuts[j]),t) for t in (0.,5.,10.,20.)],
                flags=[] if identical and cuts[j]==sample(q,"tie-low")==sample(q,"tie-high") else ["tie"])


def score(q,side,state,y,peak,size):
    x,p,m,z,e = state
    _,cuts,_,j = config(q)
    initial = tandem.budget(np.column_stack((x,p,z)),m,e)
    err = np.maximum(peak,np.max(np.abs([tandem.budget(f,m,e)-initial for f in y]),axis=0))
    flags = [label for label,d,lim in zip(("energy","momentum","action"),err,(2.e-5,1.e-8,1.e-8))
             if not d<lim]
    true = j+int(side!="low")
    want = 0 if side=="off" else true
    aim = np.array([k<want for k in range(len(cuts))])
    vs = y[-2:,1::2,1].real
    expected = p.copy()
    expected[1::2] = p[2::2]*aim
    expected[2::2] = p[2::2]*(~aim)
    defect = float(np.max(abs(y[-2:,:,1]-expected)))
    clear = min(float(np.min(abs(y[-2:,a,0]-y[-2:,b,0]))) for _,a,b,_ in e)
    writer = max(np.max(abs(y[:,0,2:]-z[0])),np.max(abs(y[:,0,0]-TIMES)))
    receipt = [int(np.sum(v>.4)) for v in vs]
    loaded = float(np.max(abs(abs(y[0,1::2,3])**2-(0 if side=="off" else prob(sample(q,side))))))
    for label,ok in (("codes",all(np.all((vs+noise>.4)==aim) for noise in (-.1,.1))),
                     ("velocity",defect<1.e-5),("separation",clear>1),("writer",writer<1.e-6),
                     ("loading",loaded<1.e-6)):
        if not ok:
            flags.append(label)
    return dict(level=size,initial=initial.tolist(),residual=err.tolist(),min_clearance=clear,
                writer=float(writer),loading=loaded,speed_error=defect,true=true,receipt=receipt,
                final=y[-1,:,1].real.tolist(),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_deadline")
    if part=="tie":
        return tie()
    if part.startswith("table-"):
        return table(int(part.split("-")[1]))
    mode,q,side = part.split("-")
    q = int(q)
    state = prepare(q,side)
    levels = []
    if mode=="ode":
        levels.append(score(q,side,state,tandem.direct(state,TIMES),np.zeros(3),"DOP853"))
    else:
        for size in (128,512,1024,2048,4096,8192):
            out,_,peak,_ = tandem.world.integrate(*(x.copy() for x in state),TIMES,size)
            current = score(q,side,state,out,peak,size)
            if levels:
                d = max(abs(a-b) for a,b in zip(current["final"],levels[-1]["final"]))
                current["change"] = d
                if d>=1.e-5:
                    current["flags"].append("refinement")
            levels.append(current)
            if len(levels)>1 and not current["flags"]:
                break
    return dict(sample=str(sample(q,side)),levels=levels,flags=levels[-1]["flags"])


def review(rows):
    flags,summary = [],{}
    for case in CASES:
        levels = rows["flow-"+case]["levels"]
        a,b = levels[-1],rows["ode-"+case]["levels"][0]
        diff = max(abs(x-y) for x,y in zip(a["final"],b["final"]))
        if diff>=1.e-5 or a["receipt"]!=b["receipt"]:
            flags.append(case)
        summary[case] = dict(output=a["receipt"][-1],true=a["true"],difference=diff,
                             level=a["level"],rejected=sum(bool(r["flags"]) for r in levels[:-1]))
    return dict(table={q:{k:v for k,v in rows[f"table-{q}"].items() if k!="scans"} for q in SIZES},
                cases=summary,rejected=sum(r["rejected"] for r in summary.values()),
                max_difference=max(r["difference"] for r in summary.values()),
                max_budget={mode:np.max([rows[mode+"-"+case]["levels"][-1]["residual"]
                                         for case in CASES],axis=0).tolist() for mode in ("flow","ode")},
                flags=flags)


if __name__=="__main__":
    run("observer-deadline",PARTS,FILES,evaluate,review)
