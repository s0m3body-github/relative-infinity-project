"""All scalar amplitudes for each candidate force shape using measured intervals."""
from functools import lru_cache
import gzip
from itertools import product
import json
import numpy as np
from . import common as c
from ..balance import assembly as a, tu

FILES = ("shapes.py","test_shapes.py","shapes.md","atom_responses.json.gz",
         "../balance/tu.py","../balance/tu_results.json","../balance/exterior_results.json",
         "../balance/assembly.py")
OLD = a.PRIOR
FAR_DATA = json.loads((c.HERE/"../balance/exterior_results.json").read_text())
FAR = [max(u[0] for u in (FAR_DATA["maryland"]["values"]["full"]["range"],
                          FAR_DATA["hanford"]["nominal"]["both"]["range"])),
       min(u[1] for u in (FAR_DATA["maryland"]["values"]["full"]["range"],
                          FAR_DATA["hanford"]["nominal"]["both"]["range"]))]
TARGET,HALF = (np.array(OLD[k]) for k in ("target","half"))
PRIMARY = np.array(OLD["groups"]["joint"])
PROFILES = ("cos","dipole","double","log","ring","screen")
MODES = ("main","negativeX","negativeY","both","taper","gap","text","uniform",
         "fixed","level","incl","aligned")
PARTS = ["tests",*("_".join(v) for v in product(MODES,PROFILES))]
PARAMS = np.array(list(product(np.arange(5.,406.,2.),(2.,3.,4.,5.,6.,8.,10.,12.,16.,20.,24.,
                    28.,32.,40.,48.,56.,64.,80.,96.,112.,128.,160.,192.,240.,300.,360.))))


def shape(family,params,b):
    x,h = params.T[:,:,None]
    r = (b[:-1]+b[1:])*.5
    def lobe(u):
        return np.cos(np.pi*.5*np.minimum(1,abs(u)))**2*(abs(u)<1)
    t = (r-x)/h
    if family=="cos":
        f = lobe(t)
    elif family=="dipole":
        f = np.sin(np.pi*t)*(abs(t)<1)
    elif family=="double":
        f = lobe(t)-lobe((r-2*x)/h)
    elif family=="log":
        f = lobe(np.log(r/x)/np.log1p(h/x))
    elif family=="ring":
        f = np.cos(2*np.pi*r/x)*np.exp(-(r/h)**2)
    elif family=="screen":
        f = np.exp(-r/x)-np.exp(-r/h)
    else:
        raise ValueError(family)
    return f*lobe(np.maximum(0,(r-700.)/100.))


@lru_cache(maxsize=1)
def receipts():
    q = json.loads(gzip.decompress((c.HERE/"atom_responses.json.gz").read_bytes()))
    assert len(q)==52 and len({v["id"] for v in q.values()})==52
    assert all(v["receipt"]==OLD["inputs"][v["id"]] for v in q.values())
    return {k:v["row"] for k,v in q.items()}


def instrument(i,b,mode,n):
    q = tu.TU[i]
    pieces = a.parts(mode,n)
    p = np.vstack([v[0] for v in pieces.values()])@tu.rotation(q,0.,mode=="level")
    w = np.concatenate([v[1] for v in pieces.values()])
    if mode!="fixed":
        p[:,:2] -= w@p[:,:2]/w.sum()
    I = w@np.sum(p[:,:2]**2,axis=1)
    raw = tu.response(q,p,b*.001,np.zeros(len(w)),w)*tu.INERTIA
    return raw/(I*q["coefficient"])


def instruments(mode,mesh):
    data = receipts()
    b = np.array(OLD["radii_mm"])
    pick = np.searchsorted(b+1.e-10,np.arange(1025))
    assert np.max(abs(b[pick]-np.arange(1025)))<1.e-8
    if mesh=="high":
        pick = np.arange(len(b))
    w = {f"corrected_{i}_{j}_{mesh}":data[f"s_{i}_{j}_{mesh}"]
         for i,j in product(range(6),range(3))}
    D = c.d.matrix(w,"corrected",mesh)
    loss = np.sum([data[f"f_{i}_{mesh}"]["loss"] for i in range(8)],0)
    atoms = np.vstack((D[:,0,None]-D[:,1:],OLD["original"]["response"][24]-loss))
    ball = [instrument(i,b[pick],mode,12 if mesh=="high" else 8) for i in range(2)]
    return b[pick],np.vstack((atoms[:,pick],ball))


def interval(x,y,take,fixed):
    # l_i + m_i B <= A <= u_i + m_i B, including negative observations.
    r = TARGET[take]/x[take]
    e = HALF[take]/abs(x[take])
    low,high = (1.,1.) if fixed else FAR
    l,u = np.r_[r-e,low],np.r_[r+e,high]
    m = np.vstack((-y[take]/x[take,None],np.zeros(y.shape[1])))
    lo,hi = np.full(y.shape[1],-.75),np.full(y.shape[1],.75)
    for i in range(len(l)):
        d = m[i]-m
        rhs = (u-l[i])[:,None]
        np.minimum(hi,np.divide(rhs,d,out=np.full_like(d,np.inf),where=d>0).min(0),out=hi)
        np.maximum(lo,np.divide(rhs,d,out=np.full_like(d,-np.inf),where=d<0).max(0),out=lo)
        hi[np.any((d==0)&(rhs<0),axis=0)] = -np.inf
    return lo,hi,l,u,m


def readings(x,y,A,B):
    values = A*x+B*y
    residual = values-TARGET
    z = 2*residual/HALF
    return dict(phase_and_torque=values.tolist(),residual=residual.tolist(),pull=z.tolist(),
                lost=[int(k) for k in PRIMARY if abs(z[k])>2+1.e-7],
                miss=np.flatnonzero(abs(z)>2+1.e-7).tolist(),worst=float(max(abs(z[PRIMARY]))))


def scan(mode,family):
    grids = [instruments(mode,key) for key in ("low","high")]
    x0,x = [r[:,0] for b,r in grids]
    records = {}
    def keep(key,A,B,price,allowed):
        record = records.setdefault(key,dict(count=0,choice=None))
        record["count"] += int(np.sum(allowed))
        if not allowed.any():
            return
        i = int(np.argmin(np.where(allowed,price,np.inf)))
        if record["choice"] and record["choice"]["price"]<=price[i]:
            return
        high = readings(x,y[:,i],A[i],B[i])
        low = readings(x0,y0[:,i],A[i],B[i])
        record["choice"] = dict(shape=params[i].tolist(),normalization=float(A[i]),
            amplitude=float(B[i]),price=float(price[i]),high=high,low=low)
    for params in np.array_split(PARAMS,12):
        y0,y = [-np.diff(r,axis=1)@shape(family,params,b).T for b,r in grids]
        for tag,group in (("primary",PRIMARY),("all",np.arange(27))):
            for fixed in (True,False):
                lo,hi,l,u,m = interval(x,y,group,fixed)
                ok = lo<=hi
                B = np.where(ok,(lo+hi)/2,0.)
                A = ((l[:,None]+m*B).max(0)+(u[:,None]+m*B).min(0))/2
                keep(tag+("/fixed" if fixed else "/free"),A,B,abs(A-1)+abs(B),ok)
        for i in (25,26):
            det = x[24]*y[i]-x[i]*y[24]
            valid = abs(det)>1.e-10
            den = np.where(valid,det,1.)
            A = (TARGET[24]*y[i]-TARGET[i]*y[24])/den
            B = (x[24]*TARGET[i]-x[i]*TARGET[24])/den
            z = abs((x[:,None]*A+y*B-TARGET[:,None])/HALF[:,None])
            valid &= (abs(B)<=.75)&(A>=FAR[0])&(A<=FAR[1])
            price = np.max(z[PRIMARY],axis=0)
            keep(f"transfer{i}",A,B,price,valid)
            keep(f"both{i}",A,B,abs(A-1)+abs(B),valid&(price<=1+1.e-8))
    return dict(results=records,initial=x.tolist(),sampled=len(PARAMS))


def trial(k):
    return c.tests("shapes") if k=="tests" else scan(*k.split("_"))


def reduce(rows):
    test = rows.pop("tests")
    settings,flags = {},[]
    for name in next(iter(rows.values()))["results"]:
        group = {k:v["results"][name] for k,v in rows.items()}
        for k,r in group.items():
            w = r["choice"]
            if w and not name.startswith("transfer") and w["high"]["lost"]:
                flags.append(k+"/"+name)
        settings[name] = dict(counts={k:r["count"] for k,r in group.items()},
             main={k:r["choice"] for k,r in group.items() if k.startswith("main_")},
             both_meshes=[k for k,r in group.items() if r["choice"] and
                          not r["choice"]["high"]["lost"] and not r["choice"]["low"]["lost"]])
    return dict(tests=test,flags=flags,families=settings,range_of_A=FAR,shapes_per_job=len(PARAMS))


if __name__=="__main__":
    c.dispatch("world-shapes",PARTS,FILES,trial,reduce)
