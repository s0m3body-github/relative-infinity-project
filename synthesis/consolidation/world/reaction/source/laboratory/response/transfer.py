"""Apply a radial change fixed in one atom experiment to another source geometry."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from gravity.tungsten_phase import action,analyse,apparatus as a
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import distance as d

HERE = Path(__file__).parent
FILES = ("transfer.md","transfer.py","test_transfer.py","distance_results.json")
SOURCES = d.SOURCES|{k:sha(HERE/k) for k in FILES}|{
    k:sha(Path(a.__file__).parent/k) for k in ("apparatus.py","action.py","analyse.py","platform.csv")}
ARCHIVE = json.loads((HERE/"distance_results.json").read_text())
# Use integer units of 50 micrometres to avoid coincident floating-point nodes.
UNITS = np.union1d(np.arange(1025)*20,np.arange(1360,2001))
B = UNITS/20000
BASE = np.flatnonzero(UNITS%20==0)
REFINE = {"low":(12,10),"middle":(32,24),"high":(72,64)}
STANFORD = {"fine":(192,6),"extra":(256,10)}
SPECIAL = ("tests","original","nominal")
GRID = dict(part=[*SPECIAL,*(f"f_{i}_{k}" for i,k in product(range(8),REFINE)),
                  *(f"s_{i}_{j}_{k}" for i,j,k in product(range(6),range(3),STANFORD))])
CHECK = (.072,.081,.090,.120,.180,.280,1.024)
SETUP = a.NOMINAL


def primitive(z,s,b):
    v = np.maximum(b*b-s*s,0.)**.5
    x = np.clip(z,-v,v)
    return np.arcsinh(x/s)-x/b


def loss(r,w,edges=B):
    # Sum w(1/r - 1/b) for r<b with a common b for all observations.
    idx = np.searchsorted(edges,r.ravel())
    def acc(y):
        return np.bincount(idx,weights=y.ravel(),minlength=len(edges))[:len(edges)].cumsum()
    return acc(w/r)-inverse(edges)*acc(w)


def layers(i,panels):
    cfg,cloud,layer = list(product(range(2),repeat=3))[i]
    centre = (SETUP.close,SETUP.far)[cfg][layer]
    apex = SETUP.apex_offset+cloud*SETUP.cloud_separation
    T = SETUP.pulse_spacing
    t,w = np.array(a.times(SETUP,panels)).T
    z = apex-SETUP.earth_g*(t-T-SETUP.apex_delay)**2/2-centre
    v = a.HBAR*a.K/a.RECOIL_MASS*np.array([-1.,1.])[:,None]
    weight = ((-1)**(cfg+cloud)*a.G*a.RECOIL_MASS/a.HBAR*
              np.array([-1.,1.])[:,None]*w[None,:]/2)
    return tuple(x.ravel() for x in (z+v*np.minimum(t,T),z+v*np.maximum(t-T,0),weight))


def inverse(edges):
    return np.divide(1.,edges,out=np.zeros_like(edges),where=edges>0)


def columns(z,weight,r,w,height,edges,absolute):
    return sum((1 if absolute else sign)*loss(np.hypot((z+sign*height/2)[:,None],r),
                            weight[:,None]*w,edges) for sign in (-1,1))


def ring(z,weight,ri,ro,rho,edges):
    def boundary(s):
        x = np.hypot(z[:,None],s)
        idx = x[:,0].argsort()
        x,w = x[idx,0],weight[idx]
        end = np.searchsorted(x,edges)
        def acc(v):
            return np.r_[0.,v.cumsum()][end]
        return edges*acc(w)-2*acc(w*x)+inverse(edges)*acc(w*x*x)
    return np.pi*rho*(boundary(ri)-boundary(ro))


def layer(i,time,space,edges=B,absolute=False,checks=CHECK):
    up,down,weight = layers(i,time)
    u,g = np.array(a.gauss4(0.,1.,1)).T
    z = (down[:,None]+(up-down)[:,None]*u).ravel()
    ww = np.outer(weight*(up-down),g).ravel()
    if absolute:
        ww,weight = abs(ww),abs(weight)
    disk = np.zeros_like(edges)
    alternate = np.zeros(len(checks))
    for centre in (2*a.RADIUS,2*np.sqrt(3)*a.RADIUS):
        s,w = np.array(action.disk_strips(centre,space)).T
        w *= 6*a.TUNGSTEN_DENSITY
        # The largest batches and the independent integral use separate meshes.
        for start in range(0,len(z),512):
            sl = slice(start,start+512)
            disk += columns(z[sl],ww[sl],s,w,a.HEIGHT,edges,absolute)
        s,w = np.array(action.disk_strips(centre,2*space+1)).T
        w *= 6*a.TUNGSTEN_DENSITY
        for j,b in enumerate(checks):
            def potential(x):
                return (primitive(x[:,None]+a.HEIGHT/2,s,b)
                        -primitive(x[:,None]-a.HEIGHT/2,s,b))
            alternate[j] += weight@((potential(up)-potential(down))@w)
    support = np.zeros_like(edges)
    for ri,ro,h,offset,rho in a.rings():
        for sign in (-1,1):
            t = z+a.HEIGHT/2-offset+sign*h/2
            support += (1 if absolute else sign)*ring(t,ww,ri,ro,rho,edges)
    def hardware(x):
        r = np.hypot(SETUP.hardware_radius,x+a.HEIGHT/2-SETUP.hardware_above_platform)
        return a.HARDWARE_KG/2*loss(r,weight,edges)
    return dict(values=np.stack((disk,support,hardware(up)+(1 if absolute else -1)*hardware(down))).tolist(),
                cross=alternate.tolist())


def bands(p,y,half):
    # Rows constrain a positive common multiplier. Empty intervals have lo > hi.
    y,half = y[:,None],half[:,None]
    r = np.where(p==0.,1.,p)
    a1,a2 = (y-half)/r,(y+half)/r
    lower = np.where(p==0.,0.,np.minimum(a1,a2))
    upper = np.where(p==0.,np.where(abs(y)<=half,np.inf,-1.),np.maximum(a1,a2))
    return np.maximum(0.,lower.max(axis=0)),upper.min(axis=0)


def run(k):
    if k in ("tests","original"):
        suite = __package__+".test_transfer" if k=="tests" else "simulator.test_tungsten"
        q = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(suite))
        return dict(ok=q.wasSuccessful(),tests=q.testsRun)
    if k=="nominal":
        return dict(components=action.contributions(panels=10),published=analyse.published_transfer())
    mode,i,*rest = k.split("_")
    if mode=="f":
        return layer(int(i),*REFINE[rest[0]])
    j,res = rest
    return d.tallies("corrected",int(i),int(j),STANFORD[res],B)


def profiles(fs,nominal,published):
    results = {}
    for group in ("primary","all","strict"):
        for family,z in ARCHIVE["results"]["corrected"][group]["1"].items():
            if z["ok"]:
                change = np.diff(fs[BASE])@(np.array(z["q"])-1)
                results[group+"/"+family] = dict(size=z["size"],delta=float(change),
                    nominal=float(nominal+change),published=float(published+change))
    return results


def index(r):
    return (UNITS[r]/20).tolist()


def assess(s,f,centre,sigma,additive,required):
    rows = ARCHIVE["standard"]["nominal"]
    selected = np.array(required)
    obs,sd = np.array([[r["observed"],np.hypot(r["se"],r["local_position_se"])] for r in rows]).T
    angle = s[:,0]
    D = s[:,1:]
    low,high = bands(angle[selected,None]-D[selected],obs[selected],2*sd[selected])
    def pick(lo,hi):
        ok = (lo<=hi)&(hi>0)
        return dict(fixed=index((lo<=1)&(hi>=1)),floating=index(ok),
                    scales=[[float(a1),float(a2)] for a1,a2 in zip(lo[ok],hi[ok])])
    solo = pick(low,high)
    a1,a2 = bands((centre-additive-f)[None,:],np.array([analyse.MEASURED-additive]),np.array([2*sigma]))
    joint = pick(np.maximum(a1,low),np.minimum(a2,high))
    # Solve on the original band grid. The last row has the same physical q.
    y = np.r_[obs[selected]-angle[selected],analyse.MEASURED-centre]
    err = np.r_[sd[selected],sigma]
    trials = {}
    for step in (4,2,1):
        m = np.diff(np.vstack((D[selected],f))[:,BASE[::step]],axis=1)
        trial = {}
        for family in ("free","weaker","soft","extra","signed"):
            q = d.solve(m,y-2*err,y+2*err,family)
            if q["ok"]:
                q.update(florence=centre+q["shift"][-1],
                         miss=np.flatnonzero(abs(angle+np.diff(D[:,BASE[::step]],axis=1)@
                            (np.array(q["q"])-1)-obs)>2*sd+1.e-6).tolist())
                if step!=1:
                    q = dict(ok=True,size=q["size"])
            trial[family] = q
        trials[str(step)] = trial
    return dict(single=solo,joint=joint,optimized=trials,centre=centre,sigma=sigma,
                residual=centre-analyse.MEASURED,additive=additive)


def compare():
    data,digests = collect("world-transfer-run",GRID,lambda q:q["sources"]==SOURCES)
    items = {k:v["row"] for (k,),v in data.items()}
    checks = {k:items[k] for k in SPECIAL[:2]}
    flags = [k for k,q in checks.items() if not q["ok"]]
    standard = items["nominal"]
    nominal = sum(standard["components"])
    published,sigma = standard["published"]
    details = {}
    idx = np.searchsorted(B,CHECK)
    assert np.all(B[idx]==CHECK)
    for k in REFINE:
        out = [items[f"f_{i}_{k}"] for i in range(8)]
        grid = np.sum([row["values"] for row in out],axis=0)
        cross = np.sum([row["cross"] for row in out],axis=0)
        f = grid.sum(axis=0)
        details[k] = dict(total=f.tolist(),components=grid[:,idx].tolist(),independent=cross.tolist(),
                          cross_error=float(max(abs(cross-grid[0,idx]))),
                          error=float(max(abs(grid[:,-1]-np.array(standard["components"])))))
    for k,q in details.items():
        q["refine"] = float(max(abs(np.array(q["total"])-f)))
    matrices = []
    for k in STANFORD:
        entries = {f"corrected_{i}_{j}_{k}":items[f"s_{i}_{j}_{k}"] for i,j in product(range(6),range(3))}
        matrices.append(d.matrix(entries,"corrected",k))
    s = matrices[-1]
    refine_s = float(np.max(abs(s-matrices[0])))
    prior = ARCHIVE["results"]["corrected"]
    if (details["high"]["error"]>1.e-7 or details["high"]["cross_error"]>5.e-6
            or details["middle"]["refine"]>2.e-5 or refine_s>1.e-5
            or max(abs(s[:,0]-np.array(prior["phase"])))>1.e-7):
        flags.append("refine")
    results = {}
    for name,pred,err,add in (("transfer",published,sigma,.000007),
                              ("nominal",nominal,analyse.STAT_ERROR,0.)):
        for group,required in (("primary",prior["required"]),("all",list(range(24)))):
            results[name+"/"+group] = assess(s,f,pred,err,add,required)
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=checks,nominal=standard,
                mm=index(slice(None)),check=CHECK,florence=details,stanford_refine=refine_s,
                fixed=profiles(f,nominal,published),results=results)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
