"""Orbit of each hidden preparation under coherent shifts and the oscillator receiver."""
import json
import sys
import numpy as np
from . import local,aperture

LAM = {"base":1/3,"weak":.18,"strong":.48}
PREVIOUS = {0:"p0",8:"plus",16:"p1",24:"minus"}


def coeff(j):
    u = np.exp(-1j*np.pi*(j%32)/16)
    return np.array([1+u,1-u])*.5


def trial(part):
    family,j,m = part.split("_")
    def init(x,case):
        u,v,*rest = local.prepare(x,"p0")
        z = coeff(int(j))[:,None]
        return z*u[:1],z*v[:1],*rest
    return aperture.keep(local.trial("p0_"+aperture.METHODS[m],initializer=init,coupling=LAM[family]))


def shift(n,k,offset):
    i = np.arange(n)
    return (i//k)*k+(i+offset)%k


def panel(trace,errs,k,offsets):
    # Score the permitted oscillator record first, then ask what the ambiguity costs.
    n = len(trace)
    i,j = np.triu_indices(n,1)
    ids = np.stack([shift(n,k,t) for t in offsets])
    data = trace[ids,:,:2].transpose(1,2,0,3).reshape(n,49,-1)
    u = errs[ids,0].max(axis=0)
    y = data[i]-data[j]
    err = u[i]+u[j]
    gap = abs(y).max(axis=2)
    full = gap.max(axis=1)
    lower = full-err
    upper = full+err
    overlap = upper<=2e-6
    unknown = (lower<=2e-6)&~overlap
    q = int(np.argmin(full))
    ti,c = np.unravel_index(abs(y[q]).argmax(),y[q].shape)
    times = (np.maximum.accumulate(gap,axis=1)-err[:,None]>2e-6).all(axis=0)
    when = np.flatnonzero(times)
    def pairs(mask):
        return np.stack((i[mask],j[mask]),axis=1).tolist()
    delta = abs(trace[i,:,2:4]-trace[j,:,2:4]).max(axis=1)
    conflict = delta-errs[i,1:]-errs[j,1:]>2e-6
    return dict(first=float(when[0]/8) if when.size else None, gap=float(full[q]),
                low=float(np.min(lower)),high=float(np.min(upper)),pair=[int(i[q]),int(j[q])],
                peak=[float(ti/8),offsets[c//2],"qs"[c%2],float(y[q,ti,c])],
                overlap=int(overlap.sum()),unresolved=int(unknown.sum()),
                overlapping_pairs=pairs(overlap),unresolved_pairs=pairs(unknown),
                clock_conflicts=int((overlap&conflict[:,1]).sum()),
                motion_conflicts=int((overlap&conflict[:,0]).sum()))


def evaluate(trace,errors,k):
    fixed = {"one":(0,),"swap":(0,k//2),"turn":(0,k//4),"three":(0,k//2,k//4)}
    panels = {key:panel(trace,errors,k,offsets) for key,offsets in fixed.items()}
    offsets = []
    for z in range(k):
        a = panel(trace,errors,k,(0,z))
        offsets.append({i:a[i] for i in ("gap","low","high","first")})
    winner = int(np.argmax([a["gap"] for a in offsets]))
    rivals = [i for i,a in enumerate(offsets) if a["high"]>=offsets[winner]["low"]]
    return dict(**panels,offsets=offsets,best=winner,contenders=rivals)


def assess(rows):
    assert len(rows)==276
    ledger = json.loads((local.AREA/"local_results.json").read_bytes())["rows"]
    for j,key in PREVIOUS.items():
        for m,v in aperture.METHODS.items():
            rows[f"base_{j}_{m}"] = aperture.keep(ledger[key+"_"+v])
    flags = [k for k,r in rows.items() if k.endswith("_fine") and (r["invalid"] or r["tap"])]
    traces,errors,controls = {},{},{}
    for a in LAM:
        y = np.array([[rows[f"{a}_{j}_{m}"]["signals"] for j in range(32)]
                      for m in aperture.METHODS])[:,:,:,:4]
        traces[a] = y[0]
        u = 4*abs(y[1:]-y[0]).max(axis=(0,2))+1e-10
        errors[a] = np.stack((u[:,:2].max(axis=1),u[:,2],u[:,3]),axis=1)
        other = (-np.arange(32))%32
        d = abs(y-y[:,other]).max(axis=(0,1,2))
        controls[a] = d.tolist()
        if max(d[:3])>=1e-8 or d[3]<=2e-6:
            flags.append("symmetry_"+a)
    panels = {}
    for k in (16,32):
        for a in (*LAM,"joint"):
            active = list(LAM) if a=="joint" else [a]
            trace = np.concatenate([traces[q][::32//k] for q in active])
            error = np.concatenate([errors[q][::32//k] for q in active])
            r = evaluate(trace,error,k)
            if k==16 and (r["three" if a=="joint" else "turn"]["low"]<=2e-6
                          or r["swap"]["clock_conflicts"]==0):
                flags.append(a+"_16")
            panels[a+"_"+str(k)] = r
    return dict(flags=flags,controls=controls,panels=panels,
                centre={k:y.tolist() for k,y in traces.items()},
                allowances={k:y.tolist() for k,y in errors.items()})


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        aperture.summary("bridge",("bridge-forecast.md","public_bridge_push.json",
            "bridge.py","local_results.json"),dict(order=list(LAM)),assess)
