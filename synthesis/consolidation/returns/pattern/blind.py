"""An intensity tracker with no spectral inputs or supplied spatial shape."""
import sys
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import outgoing as o, receivers as m

GRID = dict(separation=["11","15"],phase=["3","11","19","27","0","16"],
            law=["0","linear"],resolution=["16","32","64"])


def archive():
    return dict(code=sha(Path(__file__)),readout=m.archive())


def snapshot(x,z,n):
    y = np.sum(abs(z)**2,axis=0)
    idx = np.nonzero((y[1:-1]>=y[2:]) & (y[1:-1]>y[:-2]) & (y[1:-1]>=.002))[0]+1
    result = []
    for i in idx[np.argsort(-y[idx])]:
        pos = x[i]
        rec = dict(peak=float(pos),height=float(y[i]))
        for radius in (32,24):
            sl = slice(max(0,i-radius*n),i+radius*n+1)
            w = y[sl].copy()
            w[[0,-1]] *= .5
            c = float(np.average(x[sl],weights=w))
            rec[str(radius)] = dict(Q=float(w.sum()/n),centre=c,
                rms=float(np.sqrt(np.average((x[sl]-c)**2,weights=w))))
        result.append(rec)
    return result


def detect(frames,series,xx):
    times = np.arange(1200,1601,10)
    found,failed,chosen = [],[],[]
    for seed in frames[-1]:
        pos = seed["peak"]
        if any(abs(pos-v)<=64 for v in chosen):
            failed.append(dict(seed=seed,issues=["suppressed"]))
            continue
        chosen.append(pos)
        track = [seed]
        for options in frames[-2::-1]:
            if not options:
                break
            nxt = min(options,key=lambda r:abs(r["peak"]-track[-1]["peak"]))
            if abs(nxt["peak"]-track[-1]["peak"])>6.:
                break
            track.append(nxt)
        if len(track)!=len(times):
            failed.append(dict(seed=seed,issues=["gap or jump"],samples=len(track)))
            continue
        track.reverse()
        def values(label,k):
            return np.array([a[label][k] for a in track])
        q,c = values("32","Q"),values("32","centre")
        v,b = np.polyfit(times,c,1)
        rms = float(max(values("32","rms")))
        err = float(max(abs(c-v*times-b)))
        issues = [name for name,test in (("position",err>2.5),("width",rms>16.),
                  ("variation",np.ptp(q)>.05),("intensity",q.mean()<.25),("speed",abs(v)>.37)) if test]
        row = dict(velocity=float(v),Q=float(q.mean()),centre_rate=None,position_error=err,
            width=rms,variation=float(np.ptp(q)),Q24=float(values("24","Q").mean()),
            intercept=float(b),issues=issues,peak=pos)
        if issues:
            failed.append(row)
            continue
        t = np.arange(1200,1601)
        y = np.array([m.array(z,4,np.array([v*time+b])) for z,time in zip(series,t,strict=True)])
        row.update(centre_rate=m.rate(y,t,1),signal=float(np.min(np.linalg.norm(y,axis=1))),
                   phase_slope=float(-np.polyfit(t,np.unwrap(np.angle(y.sum(axis=1))),1)[0]),
                   positions=c.tolist(),amounts=q.tolist())
        found.append(row)
    return dict(found=sorted(found,key=lambda r:(r["velocity"],r["Q"])),failed=failed)


def run(separation,phase,law,resolution):
    n,sep = int(resolution),int(separation)
    x = o.g.m.grid(n,1640)
    z = o.start(x,n,sep,int(phase))
    def totals():
        f = o.fields(z,n,law)
        return {k:float(np.sum(f[k])/n) for k in ("Q","E","P")}
    first = totals()
    o.advance(z,n,law,1200*n,(sep+4)*n+1)
    frames = []
    sl = slice(980*n,2300*n+1,n//4)
    xx = x[sl]
    series = np.empty((401,2,len(xx)),complex)
    for i in range(401):
        if i:
            o.advance(z,n,law,n,(1199+i+sep+4)*n+1)
        if i%10==0:
            frames.append(snapshot(x,z,n))
        series[i] = z[:,sl]
    return dict(parameters=dict(separation=separation,phase=phase,law=law,resolution=resolution),
                inputs=archive(),initial=first,final=totals(),**detect(frames,series,xx))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
