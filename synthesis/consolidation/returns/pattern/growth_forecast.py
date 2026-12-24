"""Spectral forecasts and analytic comparison bounds with no late field inputs."""
from math import atan, sin, sqrt, tan, tanh, ceil, log
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import moving_zeros as z, forecast, information

MAIN = tuple(range(97, 128, 2))
MASKS = MAIN+(36, 76, 92, 157)
TIMES = (100, 200, 400, 800, 1600)
GRID = dict(phase=list(map(str,MASKS)), scan=["16","32"])
EPS = (.5, 1., 2.)


def archive():
    return dict(code=sha(Path(__file__)), solver=z.archive(),
                protocol=sha(Path(__file__).with_name("growth-protocol.md")))


def positions(t):
    return [0., .06*t]+[12*j for j in range(-(t//24), t//24+1)]


def bounds(T):
    # Analytic speed family in the proposal. Upper bounds use diameter 2 epsilon.
    tau = (T-18)/1.5
    k, scale = 0, 6.
    while scale <= tau/4:
        k += 1
        scale *= 4
    return dict(fixed=[1, ceil(41*.25/.02)],
                moving=[max(1,k), 1+ceil(11*log(.25*(1+T)/.01)/.02)],
                array=[1+int(tau/96), ceil((1+T)*.25/.02)])


def amount(r, x, t):
    a, v = r["Q"]/4., r["velocity"]
    k = sin(a)/sqrt(1-v*v)
    def f(h):
        return 4*atan(tan(a/2)*tanh(k*h))
    return f(x-v*t+12)-f(x-v*t-12)


def spectrum(phase, scan):
    # Noninteger multiples of pi/16. Keep the integer-only solver pinned.
    n = int(scan)
    wave = z.source(12, int(phase)/8)
    tol = 1.e-7 if n==16 else 1.e-9
    x = np.linspace(.015,.66,n+1)
    y = np.linspace(-.41,.41,n+2)
    mesh = x[:,None]+1j*y
    f = np.concatenate([z.transmit(wave,16,k,tol)
            for k in np.array_split(mesh.ravel(),n//2)]).reshape(mesh.shape)
    up = np.angle(f[:,1:]*np.conj(f[:,:-1]))
    across = np.angle(f[1:,:]*np.conj(f[:-1,:]))
    turns = np.rint((across[:,:-1]+up[1:,:]-across[:,1:]-up[:-1,:])/(2*np.pi)).astype(int)
    roots, issues = [], []
    def residual(w):
        a = z.transmit(wave,16,np.array([complex(*w)]),tol/20)[0]
        return [a.real,a.imag]
    for i,j in zip(*np.nonzero(turns)):
        sol = z.cell_solve(residual,[x[i],y[j]],[x[i+1],y[j+1]])
        a,b = map(float,sol.x)
        err = float(np.linalg.norm(sol.fun))
        if turns[i,j]!=1 or err>1e-7 or not sol.success:
            issues.append([int(i),int(j),int(turns[i,j]),a,b,err])
        roots.append(dict(angle=a,rapidity=b,Q=4*a,velocity=float(np.tanh(b)),
                          centre_rate=float(np.cos(a)/np.cosh(b)),residual=err))
    return dict(parameters=dict(phase=phase,scan=scan),inputs=archive(),roots=roots,
                issues=issues,winding=int(turns.sum()),minimum=float(abs(f).min()))


def views(table):
    for j,t in enumerate(TIMES):
        h = [np.asarray([row[str(k)] for row in table]) for k in TIMES[:j+1]]
        for name, sl in (("central",slice(0,1)),("moving",slice(1,2)),("array",slice(2,None))):
            yield str(t)+"/"+name, h[-1][:,sl]
            yield str(t)+"/"+name+"_history", np.hstack([a[:,sl] for a in h])


def summaries(table):
    return {name:{str(e):information.cover(y,e) for e in EPS} for name,y in views(table)}


def evaluate():
    source = archive()
    rows, hashes = collect("recurring-growth-forecast-run",GRID,lambda r:r["inputs"]==source)
    flags, groups, speeds = [], {}, []
    for m in MASKS:
        key = str(m)
        s = forecast.select(rows[key,"16"],rows[key,"32"])
        roots = s["all_roots"]
        if s["flags"]:
            flags.append([m,s["flags"]])
        if m in MAIN:
            if len(roots)!=2 or min(r["Q"] for r in roots)<=.8:
                flags.append([m,"expected bright pair"])
            speeds.append(max((r["velocity"] for r in roots),default=0.))
        # Keep every candidate in the proxy, even if a flag prevents credit.
        s["proxy"] = {str(t):[100/2.4*sum(amount(r,x,t) for r in roots) for x in positions(t)]
                      for t in TIMES}
        groups[key] = s
    if not all(a<b for a,b in zip(speeds,speeds[1:])) or not speeds[0]<.06<speeds[-1]:
        flags.append("speed prior")
    return dict(archive=source,inputs=hashes,phases=MASKS,groups=groups,flags=flags,
                speeds=speeds,secants=(np.diff(speeds)*64/np.pi).tolist(),
                bounds={str(t):bounds(t) for t in (200,400,800,1600,3200,6400,10**9)},
                proxy={tag:summaries([groups[str(m)]["proxy"] for m in panel])
                       for tag,panel in (("main", MAIN), ("all",MASKS))})


if __name__ == "__main__":
    if len(sys.argv)==1:
        evidence("summary",evaluate())
    else:
        evidence("reading",spectrum(*sys.argv[1:]))
    verdict("diagnostic")
