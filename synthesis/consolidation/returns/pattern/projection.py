"""A receiver moving on a fixed spectral ray, independent of which peak is brightest."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .review import read,HERE
from . import outgoing as o

GRID = dict(phase=["0","16"],law=["0","linear"],resolution=["16","32","64"])


def archive():
    return dict(code=sha(Path(__file__)),modes=sha(HERE/"mode_inputs.json"),evolution=o.archive())


def modes(phase):
    coarse,last = sorted([s["data"] for s in read("mode_inputs") if s["data"]["parameters"]["phase"]==phase],
                         key=lambda r:int(r["parameters"]["scan"]))
    out = {}
    for a,b in zip(coarse["roots"],last["roots"],strict=True):
        if max(abs(a[k]-b[k]) for k in ("angle","rapidity"))>1.e-6:
            raise ArithmeticError("unresolved initial data")
        name = "centre" if abs(b["velocity"])<.01 else "right" if b["velocity"]>0 else "left"
        if name in out:
            raise ArithmeticError("ambiguous spectral ray")
        out[name] = b
    return out


def inspect(x,z,n,density,m,t,shift,radius):
    mid = t*m["velocity"]+shift
    mask = abs(x-mid)<=radius
    dx = x[mask]-mid
    target = o.g.wave(dx,m["angle"],np.sinh(m["rapidity"]),0.)
    field = z[:,mask]
    weights = density["Q"][mask]
    q,e,p = (float(np.sum(density[k][mask])/n) for k in ("Q","E","P"))
    mean = float(np.average(dx,weights=weights))
    c = np.vdot(target,field)*np.exp(1j*m["centre_rate"]*t)
    return dict(Q=q,E=e,P=p,mass=float(np.sqrt(e**2-p**2)) if e>abs(p) else None,
        overlap=o.g.m.overlap(target,field),phase=float(np.angle(c)),
        projected_Q=float(abs(c)**2/(n*np.vdot(target,target).real)),
        accepted=float(np.vdot(target,target).real/(n*m["Q"])),
        centre=mid+mean,offset=mean,rms=float(np.sqrt(np.average((dx-mean)**2,weights=weights))))


def run(phase,law,resolution):
    n = int(resolution)
    x = o.g.m.grid(n,1650)
    z = o.start(x,n,12,int(phase))
    points = modes(phase)
    shifts = {}
    path = {k:[] for k in points}
    before = o.fields(z,n,law)
    control = {}
    for t in (400,800,1200,1600):
        o.advance(z,n,law,400*n,(t-400+16)*n+1)
        fields = o.fields(z,n,law)
        control[str(t)] = {k:float(np.sum(v-before[k])/n) for k,v in fields.items()}
        for name,m in points.items():
            radius = 48 if abs(m["velocity"])>.2 else 24
            if t==400:
                shifts[name] = inspect(x,z,n,fields,m,t,0.,radius)["offset"]
            path[name].append({label:inspect(x,z,n,fields,m,t,shifts[name],r)
                               for label,r in (("wide",radius),("narrow",radius//2))})
    return dict(inputs=archive(),parameters=dict(phase=phase,law=law,resolution=resolution),
                control=control,shifts=shifts,path=path,modes=points)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
