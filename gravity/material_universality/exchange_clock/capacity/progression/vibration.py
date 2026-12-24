"""One transported spin and axial vibration, observed at specified apparatus events."""
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import expm
from rip_queue.science import evidence, verdict
from .. import tagloss as t, joint_tags as j

# Pulse lengths start at the fastest quoted rotation. Durations in microseconds.
GRID = tuple(product([12.5+.25*i for i in range(32)],
                     (0.,.01,.02,.03,.04,.05,.06,.07,.08,.09,.095,.105,.14,.18)))
TRIAL = tuple((b/1000.,mode,v) for b in range(-120,121,15) for mode,vs in (
    ("off",(0.,)),("spin",(.001,.002,.005,.01,.02,.035,.05,.075,.10,.15)),
    ("shared",(.001,.002,.005,.01,.02,.035,.05,.075,.10,.15))) for v in vs)
LEVELS = (10,16)
OUT = ("long","short")
HERE = Path(__file__).resolve().parents[1]
REFERENCE = json.loads((HERE/"data/readout-priority.json").read_text())["report"]["all"]["rows"]
KEEP = {k:np.array([r["two"] in ("reference_only","both_pass") for r in
        sorted([z for z in REFERENCE if z["group"]==("undo/prior" if k=="4B" else k)],
               key=lambda z:int(z["label"].split("/")[1]))]) for k in t.PANELS}
BAR = {k:np.array([e or np.nan for e in j.SE[k]]) for k in t.PANELS}
STEPS = (4,6,8,10,12,16,20,24)


@lru_cache(maxsize=64)
def modes(alpha,n):
    b = np.diag(np.sqrt(np.arange(1,n)),1)
    displace = expm(alpha*(b.T-b))
    weights = (1.2/2.2)**np.arange(n)
    weights /= weights.sum()
    return displace,weights,float(1-weights @ (np.diag(displace)**2))


def predict(duration,alpha,bias,mode,load,n,labels=False,wrong=False):
    # The independent clock drives both protocols. Relabel every event by u=log(1+t/100).
    def elapsed(x,h):
        if not (labels or wrong):
            return h
        l,r = np.log1p(x/100.),np.log1p((x+h)/100.)
        return 100*((r-l) if wrong else np.expm1(r)-np.expm1(l))
    displace,weights,exc = modes(alpha,n)
    number = np.arange(n)
    rate = 1/(1+load*number) if mode!="off" else np.ones(n)
    omega = 2*np.pi*.120*number*(rate if mode=="shared" else 1.)
    def coin(x,scale):
        h = duration*abs(scale)
        dt = elapsed(x,h)
        angle = np.sign(scale)*(.75*np.pi)*(1+bias)*rate*dt/duration
        return np.cos(angle),np.sin(angle),np.exp(-1j*omega*dt)
    def pulse(y,c):
        a,b,phase = (v[:,None] for v in c)
        up,dn = y[:,0],y[:,1]
        return np.stack((a*up+b*dn,a*dn-b*up),axis=1)*phase
    def move(y,k,x):
        half = np.exp(-.5j*omega*elapsed(x,19.))
        out = np.empty_like(y)
        for spin,sign in enumerate((k,-k)):
            op = displace if sign>0 else displace.T
            mat = half[:,None]*op*half[None,:]
            out[:,spin] = np.roll(mat @ y[:,spin],sign,axis=0)
        return out
    def initial(N,a):
        y = np.zeros((2*N+1,2,n,n),complex)
        y[N] = (np.array(a)/np.linalg.norm(a))[:,None,None]*np.diag(np.sqrt(weights))
        return y
    errors = []
    def stats(p):
        errors.append(abs(p.sum()-1))
        x = np.arange(len(p))-len(p)//2
        return float(np.sqrt(max(0.,p @ (x-x@p)**2)))
    def prob(y):
        return np.sum(abs(y)**2,axis=(1,2,3))
    rows,widths = {},[]
    for name,N,init in (("1D",24,(1,1j)),("1E",6,(0,1))):
        y = initial(N,init)
        x = 0.
        for i in range(N):
            y = move(pulse(y,coin(x,-1)),(-1)**i,x+duration)
            x += duration+19
            if (i+1) in STEPS and N==24:
                widths.append(stats(prob(y)))
            if i==5:
                rows[name] = prob(y)[N-6:N+7:2]
                if name=="1D":
                    state,turn = y[12:37].copy(),x
                    for key,v in t.s.PANELS.items():
                        z = y[N-6:N+7:2]
                        rows[key] = np.sum(abs(v[0].conjugate()*z[:,0]+v[1].conjugate()*z[:,1])**2,
                                           axis=(1,2))/np.linalg.norm(v)**2
    for name,scale in zip(OUT,(1.,-1/3)):
        y,x = state,turn
        for i in reversed(range(6)):
            y = pulse(move(y,-(-1)**i,x),coin(x+19.,scale))
            x += 19.+abs(scale)*duration
        rows[name] = prob(y)[::2]
        stats(rows[name])
    # Randomized control: no echo, 400 us wait, complete dephasing in spin,
    # site and axial number after rotation and after each shift.
    z = np.zeros((49,2,n))
    z[24] = .5*weights
    x = 0.
    for i in range(24):
        a,b,_ = coin(x,1/3)
        p = a*a*z + b*b*z[:,::-1]
        for spin,sign in enumerate(((-1)**i,-(-1)**i)):
            op = displace if sign>0 else displace.T
            z[:,spin] = np.roll(p[:,spin] @ (op**2).T,sign,axis=0)
        x += 400+duration/3+19
        if i+1 in STEPS:
            widths.append(stats(z.sum(axis=(1,2))))
        if i==5:
            rows["1G"] = z.sum(axis=(1,2))[18:31:2]
    error = float(max(errors))
    if error>1e-10 or len(widths)!=16:
        raise ValueError("invalid motion history")
    return rows,np.array(widths),exc,error


def summary(rows,widths):
    rms = lambda y:float(np.sqrt(np.mean(y**2)))
    delta = {k:p-t.OBS["4B" if k in OUT else k] for k,p in rows.items()}
    w = widths-t.WIDTH
    res = [rms(delta["1D"]),rms(w[:5]),rms(w[5:8]),rms(delta["1E"]),
           rms(delta["1G"]),rms(w[8:]),rms(np.stack([delta[k] for k in t.s.PANELS]))]
    kept = sum(int(np.sum(KEEP[k] & (abs(v)<=2*BAR[k]+1.e-13)))
               for k,v in delta.items() if k not in OUT)
    for k in OUT:
        res.extend((float(rows[k][6]),rms(delta[k])))
    for k in OUT:
        ok = abs(delta[k])<=2*BAR["4B"]+1.e-13
        res.extend((kept+int(sum(ok & KEEP["4B"])),int(ok[6]),int(ok[11])))
    return res


def packet(i,tests=TRIAL):
    out = []
    for trial in tests:
        a,b = (predict(*GRID[i],*trial,n) for n in LEVELS)
        change = max(float(np.max(abs(a[0][k]-b[0][k]))) for k in b[0])
        out.append([b[2],change,float(max(abs(a[1]-b[1]))),max(a[3],b[3]),
                    *summary(b[0],b[1]),*summary(a[0],a[1])[-6:]])
    return dict(block=i,setting=GRID[i],rows=out)


def details(i,k,n):
    rows,w,ex,err = predict(*GRID[i],*TRIAL[k],n)
    return dict(levels=n,excitation=ex,norm_error=err,score=summary(rows,w),widths=w.tolist(),
                panels={p:v.tolist() for p,v in rows.items()},
                residuals={p:(v-t.OBS["4B" if p in OUT else p]).tolist() for p,v in rows.items()})


def reduce(packets):
    todo = set(range(len(GRID)))
    values = np.empty((len(GRID),len(TRIAL),27))
    for params,files in packets:
        a = files["vibration.json"]
        i = int(params["block"])
        if i not in todo or a["block"]!=i or list(a["setting"])!=list(GRID[i]):
            raise ValueError("motion grid")
        todo.remove(i)
        values[i] = a["rows"]
    if todo or not np.isfinite(values).all() or sum(map(np.sum,KEEP.values()))!=21:
        raise ValueError("missing records")
    result = {}
    for family in ("off","spin","shared"):
        group = np.array([mode==family for _,mode,_ in TRIAL])[None,:]
        for label,valid in (("all",values[:,:,0]>=0),("limited",values[:,:,0]<.03)):
            mask = valid & group
            scores = values[mask]
            base = scores[:,4:6].min(axis=0)
            penalty = (scores[:,4:6]/base).max(axis=1)
            best = int(penalty.argmin())
            i,k = map(int,np.argwhere(mask)[best])
            hits = {}
            for offset,name in enumerate(OUT):
                col = 15+offset*3
                kept = scores[:,col]==21
                centre = scores[:,col+1]==1
                both = kept & centre
                fine = both & (scores[:,col+6]==21) & (scores[:,col+7]==1)
                hits[name] = dict(preserved=int(kept.sum()),centre=int(centre.sum()),
                    both=int(both.sum()),both_levels=int(fine.sum()),
                    plus5_with_both=int((both & (scores[:,col+2]==1)).sum()),
                    max_kept_at_centre=int(max(scores[centre,col],default=0)))
            result[family+"/"+label] = dict(settings=len(scores),intersections=hits,
                forward_floor=base.tolist(),relative_worst=float(penalty[best]),
                ties=int((penalty<=penalty[best]+1.e-13).sum()),
                point=[*GRID[i],*TRIAL[k]],grid=[i,k],selected=scores[best].tolist(),
                predictions=[details(i,k,n) for n in (10,16,24,32)])
    return dict(count=len(GRID)*len(TRIAL),selection=result,
                worst_norm=float(values[:,:,3].max()),observations=t.w.POSITIONS,
                reference=details(0,TRIAL.index((0.,"off",0.)),16))


def main(block):
    if block=="test":
        from . import test_vibration
        tests = unittest.defaultTestLoader.loadTestsFromModule(test_vibration)
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("motion tests")
        evidence("preview",packet(9,TRIAL[:4]))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("progress-vibration")
        evidence("vibration",dict(reduce(packets),inputs=hashes))
    else:
        evidence("vibration",packet(int(block)))
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
