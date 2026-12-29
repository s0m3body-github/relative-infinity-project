"""Clocked delivery, correlated faults, source replacement and interleaved reuse."""
from fractions import Fraction as F
from itertools import product
from math import log2,sqrt
import numpy as np
from ..feedback.echo import compare
from ..photons.pixels import response
from .spin import X,Z,I,mean

BITS = (0,1)
MODES = ("live","common","independent","bypass","replay","new","ordered","leak")


def pair(x,y):
    # Separated projectors on the prepared pair produce classical messages.
    a,b = (Z,X)[x],(Z+(-1)**y*X)/sqrt(2)
    return {(r,s):mean(np.kron((I+(-1)**r*a)/2,(I+(-1)**s*b)/2))
            for r,s in product(BITS,repeat=2)}


def mutual(joint):
    z = joint/joint.sum()
    prod = z.sum(axis=1)[:,None]*z.sum(axis=0)[None,:]
    return float(sum(p*log2(p/q) for p,q in zip(z.flat,prod.flat) if p))


def packets(mode,x,y):
    if mode=="leak":
        return {(0,0):.5,(1,1):.5}
    if mode=="ordered":
        # Explicit extra channel. B has access to X irrespective of separation.
        p = (1-1/sqrt(2))/2
        return {(seed,seed^(x&y)^fault):(.5*p if fault else .5*(1-p))
                for seed,fault in product(BITS,repeat=2)}
    return pair(x,y)


def crossing(mode,source,other,x,remote,mask,fault):
    # Mask is delivered separately. An ordered pair already used its extra channel.
    wire = source^fault
    if mode in ("replay","new"):
        reply = other
    elif mode=="bypass":
        reply = source       # redundant second physical carrier
    elif mode=="leak" and remote is not None:
        reply = wire^(x&remote)
    else:
        reply = wire^mask
    _,cells,answer = response(0,wire,cut=reply)
    return cells[1],answer


def episode(mode,h,d,p,fault=0):
    """Integrate all outcomes. Settings start at tick zero, replies arrive at 2h."""
    score = 0.
    task = 1
    marginal = np.zeros((2,2))
    tables = []
    one = joint = error = 0.
    for x,y in product(BITS,repeat=2):
        pairs = np.zeros((4,4))
        local = np.zeros((2,2))
        aux = (pair(x,y) if mode=="new" else
               {(i,j):.25 for i,j in product(BITS,repeat=2)} if mode=="replay" else
               {(0,0):1.})
        weights = (1-p,p)
        masks = ({(i,i):weights[i] for i in BITS} if mode=="common" else
                 {(i,j):weights[i]*weights[j] for i,j in product(BITS,repeat=2)}
                 if mode=="independent" else {(0,0):1.})
        for (a,b),mass in packets(mode,x,y).items():
            for (u,v),prior in aux.items():
                for (i,j),w in masks.items():
                    r,first = crossing(mode,a,u,x,y if d<=2*h else None,i,fault)
                    s,last = crossing(mode,b,v,y,None,j,0)
                    task = min(task,first,last)
                    local[a,r] += mass*prior*w
                    pairs[2*a+b,2*r+s] += mass*prior*w
        # The later receiver has the records from the two first visits.
        obs = pairs.sum(axis=0)
        tables.append(obs)
        score += (-1)**(x*y)*float(obs[0]-obs[1]-obs[2]+obs[3])
        marginal[x,y] = obs[2]+obs[3]
        one += mutual(local)/4
        joint += mutual(pairs)/4
        error += float(local[1,0]+local[0,1])/4
    return dict(score=score,task=task,one=one,joint=joint,flip=error,
                spread=float(max(abs(marginal.flatten()-.5))),visited=2*h,
                collective=2*h+1+(d+1)//2,records=np.array(tables).tolist())


def check(h,d):
    v = {m:episode(m,h,d,.5) for m in MODES}
    live = np.array(v["live"]["records"])
    error = max(float(abs(live-v[m]["records"]).max())
                for m in ("common","new","ordered","bypass"))
    changed = {m:episode(m,h,d,.5,1)["score"] for m in MODES}
    error = max(error,abs(changed["live"]+sqrt(8)),abs(changed["bypass"]-sqrt(8)),
                abs(v["common"]["one"]),abs(v["new"]["joint"]),
                abs(v["common"]["joint"]-v["live"]["joint"]+1),
                abs(v["leak"]["score"]-(4 if d<=2*h else 2)))
    sweep = []
    for k in range(17):
        p = k/32
        a,b = [episode(m,h,d,p)["score"] for m in ("common","independent")]
        error = max(error,abs(a-sqrt(8)),abs(b-sqrt(8)*(1-2*p)**2))
        sweep.append([p,a,b])
    for u in v.values():
        u.pop("records")
        error = max(error,u["spread"],1-u["task"])
    return dict(flags=[] if error<1e-12 else ["record"],h=h,d=d,error=error,
                example=v if (h,d)==(2,8) else {},sweep=sweep if (h,d)==(2,8) else [],
                attack=v["leak"]["score"],joint_time=v["leak"]["collective"])


def twins(i,n):
    """Shared switch and polarity. Integrate both paired and delayed experiments."""
    t = F(i,n)
    def readings(x,y,eta,reset,invert):
        xy = [F(0)]*4
        for g,polarity,f,overwrite,b in product(BITS,repeat=5):
            prob = ((t if g else 1-t)*(eta if f else 1-eta)*
                    (reset if overwrite else 1-reset)/4)
            gate = g^invert
            a = polarity^(gate&x)
            z = (b if overwrite else (polarity^(gate&y)))^f
            # The comparison station sees only the two visits.
            visits = [response(0,u)[1][1] for u in (a,z)]
            xy[2*visits[0]+visits[1]] += prob
        return xy
    checked = recovered = alias = 0
    flags = []
    for e,r in product(range(5),range(5)):
        for inverted in BITS:
            eta,renewal = F(e,8),F(r,4)
            def mismatch(x,y,d):
                v = readings(x,y,eta,d,inverted)
                if v[0]+v[1]!=F(1,2) or v[0]+v[2]!=F(1,2):
                    flags.append("marginal")
                return v[1]+v[2]
            same,cross = [mismatch(0,y,F(0)) for y in BITS]
            delayed = mismatch(0,1,renewal)
            reset = mismatch(0,1,F(1))
            eff = 1-t if inverted else t
            if (same!=eta or cross!=eta+(1-2*eta)*eff or reset!=F(1,2)
                    or delayed!=(1-renewal)*cross+renewal/2):
                flags.append("control")
            if same<F(1,2):
                recovered += int((cross-same)/(1-2*same)==eff)
            if inverted and same<F(1,2) and t!=F(1,2):
                alias += int((cross-same)/(1-2*same)!=t)
            checked += 1
    return dict(flags=flags,checked=checked,recovered=recovered,alias=alias,
                echo=compare(i%2,i//2%2)["reply"])
