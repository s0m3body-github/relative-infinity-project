"""One equatorial radius at one radio mass, viewed by both J0614 reductions."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from ..dynamics import transfer as t

FOLDER = Path(__file__).with_name("nicer")
TABLES = {label+q: FOLDER/(stem.format(q)) for label,stem in (
    ("Mauviard","J0614_STPDT_{}.txt"),("Miller","contour{}_mr.txt")) for q in ("68","95")}
GRID = dict(name=list(t.ARCHIVE),axis=list(t.m.AXES),block=[str(k) for k in range(25)])
DENSITY = 4000
START = 4800
STOP = 6800


def archive():
    return dict(**t.archive(),tables={k:sha(v) for k,v in TABLES.items()},section=sha(Path(__file__)))


def release():
    out = {}
    for key,path in TABLES.items():
        p = np.loadtxt(path)
        if key.startswith("Mauviard"):
            p = p[:,::-1]
        if (p.shape[1]!=2 or not np.array_equal(p[0],p[-1]) or not np.all(np.isfinite(p))
                or np.min(p[:,0])<=START/DENSITY or np.max(p[:,0])>=STOP/DENSITY):
            raise ValueError(f"{key} contour open or outside search")
        out[key] = p
    return out


def section(p,mass):
    # Half-open edge convention avoids double counting vertices. Keep all components.
    m0,r0 = p[:-1].T
    m1,r1 = p[1:].T
    use = (m0>mass)!=(m1>mass)
    frac = (mass-m0[use])/(m1[use]-m0[use])
    ends = np.sort(r0[use]+frac*(r1[use]-r0[use]))
    if len(ends)%2:
        raise ArithmeticError("odd contour crossing count")
    return ends.reshape(-1,2).tolist()


def clearance(r,spans):
    # Positive in a gap or beyond either edge, negative inside. Residual sign
    # (above or below the nearest accepted radius) is stored separately.
    return min((max(lo-r,r-hi) for lo,hi in spans),default=None)


def residual(r,spans):
    return min((t.m.distance(r,s) for s in spans),key=abs,default=None)


def read(gas,axis,mass,polygons):
    spans = {k:section(p,mass) for k,p in polygons.items()}
    row = dict(mass=mass,spans=spans)
    for mode,hz in (("spin",t.PSR["spin"]),("static",0.)):
        candidate = t.find(gas,mass,axis,hz)
        if candidate is None:
            row[mode] = None
            continue
        r = candidate["km"]
        stable = t.m.radial(gas,candidate["base"],560 if axis=="count" else 960)
        row[mode] = dict(radius=r,window=bool(candidate["window"]),
                         target_error=abs(candidate["mass"]-mass),
                         square=stable["square"],reference=stable["ref"],closure=stable["residual"],
                         marginal=[t.m.distance(r,v) for v in t.PSR["intervals"]],
                         km={k:residual(r,p) for k,p in spans.items()},
                         edge={k:clearance(r,p) for k,p in spans.items()})
    return row


def run(name,axis,block):
    a = START+int(block)*80
    material = t.gas(name)
    polygons = release()
    end = STOP+1 if block==GRID["block"][-1] else a+80
    return dict(parameters=dict(name=name,axis=axis,block=block),inputs=archive(),
        rows={str(i):read(material,axis,i/DENSITY,polygons) for i in range(a,end)})


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
