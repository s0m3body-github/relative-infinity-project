"""Two massive bands, a rank-one contact and a charge-conserving hopping control."""
from itertools import combinations
from math import cos, pi, sin
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from . import current, shared
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = shared.FILES+[HERE/n for n in ("shared.py","bound-protocol.md",
                                       "bound-push.json","test_bound.py")]
PARTS = ["tests"]+[
    f"pair-{i}-{j}-{n}-{k}" for i in range(3) for j in range(2)
    for n in range(2,7) for k in range(2)]
LAWS = ("plain","hop")


def band(k,m,h,c):
    a,_,p,r = current.symbol(k,h,c)
    e = np.hypot(m,a)
    v = p/e
    return e,v,(r-v*v)/e


def trial(m,B,h,c,N):
    M = 1-B
    k = (np.arange(N)+.5-N/2)*(2*pi/(h*N))
    e2,v2,t2 = band(k,1-m,h,c)
    e1,v1,t1 = band(-k,m,h,c)
    w = 1/(e1+e2-M)
    A = float(w.mean())
    g = 1/A
    contacts = A*A/float(np.mean(w*w))
    norm = w*w/np.mean(w*w)
    raw = float(np.mean(norm*(t1-2*v1*v1*w)))
    weighted = float(np.mean(norm*(m*m*t1+(1-m)**2*t2-2*w*(m*v1+(1-m)*v2)**2)))
    L = (1/M-raw)/(h*h*contacts)
    scale = np.array([np.mean(norm*m/e1),np.mean(norm*(1-m)/e2)])
    out = dict(m=m,B=B,h=h,c=c,count=N,g=g,L=L,weight=contacts,raw=raw,
               weighted=weighted,rest_scale=scale.tolist())
    flags = []
    if not raw<=1 or not L>0 or abs(raw-weighted)>1.e-7:
        flags.append("inertia")

    for name,l in (("plain",0.),("hop",L)):
        def strength(p):
            return g-2*l*sin(h*p/2)**2

        def root(p,a):
            coupling = strength(p)
            if coupling<=0:
                return None
            edge = float(np.min(a+e2))
            def secular(t):
                return np.mean(1/(a+e2-t))*coupling-1
            return brentq(secular,edge-2*coupling,np.nextafter(edge,-np.inf),
                          xtol=2.e-15,rtol=1.e-15)

        curv = raw+l*h*h*contacts
        centered = []
        for u in (.004,.002):
            pair = [root(sign*u,band(sign*u-k,m,h,c)[0]) for sign in (-1,1)]
            centered.append(((pair[0]-M)+(pair[1]-M))/(u*u))
        estimate = (4*centered[1]-centered[0])/3
        if abs(estimate-curv)>1.e-6:
            flags.append(name+" difference")
        states,archive,probes = [],[],[]
        for p in (0.,.35,1.):
            a,v,_ = band(p-k,m,h,c)
            E = root(p,a) if p else M
            if E is None:
                states.append(dict(p=p,g=strength(p),bound=False))
                continue
            psi = 1/(a+e2-E)
            psi /= np.sqrt(np.mean(psi**2))
            amp = float(psi.mean())
            speed = float(np.mean(psi*psi*v))+l*h*sin(h*p)*amp*amp
            clocks = np.array([np.mean(psi*psi*m/a),np.mean(psi*psi*(1-m)/e2)])/scale
            point = float(band(p,M,h,c)[0])
            group = shared.state(M,h,1,c,abs(speed)) if p else dict(ready=True,G=1.)
            matched = 1/group["G"] if group["ready"] else None
            residual = float(max(abs((a+e2-E)*psi-strength(p)*amp)))
            if residual>1.e-10:
                flags.append(name+" eigenvector")
            states.append(dict(p=p,g=strength(p),E=E,velocity=speed,bound=True,
                               clocks=clocks.tolist(),point=M/point,matched=matched,
                               energy_error=E-point,edge=float(min(a+e2)-E),residual=residual))
            archive.append((p,E,psi,a,amp))

        for (p,E,y,a,u),(t,T,z,b,v) in combinations(archive,2):
            q = t-p
            K = float(current.symbol(q,h,c)[0])
            F = float(np.mean(y*z))
            charged = float(np.mean(y*z*(b-a)))/K
            pair = (strength(p)-strength(t))*u*v/K
            bare = K*charged-(T-E)*F
            defect = bare+K*pair
            probes.append(dict(p=p,t=t,K=K,F=F,charged=charged,pair=pair,bare=bare,defect=defect))
            if abs(defect)>1.e-10 or (l and abs(bare)<1.e-10):
                flags.append(name+" continuity")
        out[name] = dict(curvature=curv,centered=centered,estimate=estimate,states=states,probes=probes)
    out["flags"] = flags
    return out


def comparison(a,b,swap=False):
    diffs = []
    for key in LAWS:
        diffs.append(abs(a[key]["curvature"]-b[key]["curvature"]))
        for r,q in zip(a[key]["states"],b[key]["states"],strict=True):
            if r["bound"]!=q["bound"]:
                return 1.
            if r["bound"]:
                clocks = q["clocks"][::-1] if swap else q["clocks"]
                diffs.extend(abs(x-y) for x,y in zip(r["clocks"],clocks,strict=True))
                diffs.extend(abs(r[k]-q[k]) for k in ("E","velocity"))
    return max(diffs)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_bound")
    i,j,n,k = map(int,part.split("-")[1:])
    levels = [trial((.2,.5,.8)[i],(.005,.02)[j],2.**-n,k/6,count)
              for count in (4096,16384,65536)]
    diffs = [comparison(a,b) for a,b in zip(levels,levels[1:])]
    flags = list(levels[-1]["flags"])
    if diffs[-1]>1.e-7:
        flags.append("refinement")
    return dict(levels=levels,diffs=diffs,flags=flags)


def review(rows):
    a = {k:v for k,v in rows.items() if k.startswith("pair-")}
    swap = []
    for key,row in a.items():
        _,i,j,n,k = key.split("-")
        other = a[f"pair-{2-int(i)}-{j}-{n}-{k}"]
        swap.append(comparison(row["levels"][-1],other["levels"][-1],True))
    fine = [v["levels"][-1] for v in a.values()]
    laws = {}
    for key in LAWS:
        data = [v[key] for v in fine]
        probes = [p for u in data for p in u["probes"]]
        moving = [r for u in data for r in u["states"] if r["p"] and r["bound"]]
        def span(values):
            return [min(values),max(values)]
        laws[key] = dict(available=len(moving),probes=len(probes),
                         error=max(abs(v["curvature"]-v["estimate"]) for v in data),
                         bare=span([abs(p["bare"]) for p in probes]),
                         final=max(abs(p["defect"]) for p in probes),
                         deviation=span([r["energy_error"] for r in moving]),
                         split=max(abs(r["clocks"][0]-r["clocks"][1]) for r in moving),
                         point=max(abs(y-r["point"]) for r in moving for y in r["clocks"]),
                         matched=max(abs(y-r["matched"]) for r in moving if r["matched"] is not None
                                     for y in r["clocks"]))
    return dict(laws=laws,exchange=max(swap),curvature=[min(v["raw"] for v in fine),max(v["raw"] for v in fine)],
                weighted=max(abs(v["raw"]-v["weighted"]) for v in fine),
                disagreements=[sum(bool(v["levels"][j]["flags"]) for v in a.values()) for j in range(3)],
                unresolved=[sum(v["diffs"][j]>1.e-7 for v in a.values()) for j in range(2)],
                changes=[max(v["diffs"][j] for v in a.values()) for j in range(2)],
                flags=[] if len(a)==60 and max(swap)<1.e-8 else ["exchange"])


if __name__=="__main__":
    run("emitter-bound",PARTS,FILES,evaluate,review)
