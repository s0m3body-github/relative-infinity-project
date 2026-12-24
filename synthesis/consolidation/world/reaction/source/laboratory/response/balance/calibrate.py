"""One calibration shared by the glass, steel and both rubidium instruments."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from scipy.optimize import linprog
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import mixture as m,transfer as t
from . import tu

HERE = Path(__file__).parent
FILES = ("tu.py","test_tu.py","tu.md","periods.csv","calibrate.py",
         "../mixture_results.json","exterior_results.json")
SOURCES = m.SOURCES|{k:sha(HERE/k) for k in FILES}
PRIOR = json.loads((HERE/"../mixture_results.json").read_text())["results"]["second"]["cases"]
FIRST = PRIOR["published/primary"]
FAR = json.loads((HERE/"exterior_results.json").read_text())
NOMINAL = m.D["standard"]["nominal"]
COARSE = np.arange(1025)/1000
BASE = np.unique(np.r_[COARSE,np.arange(1281)/8000])
ORIGINAL = np.array(FIRST["mm"])*.001
B = np.unique(np.r_[BASE,ORIGINAL])
PICK = np.searchsorted(B,ORIGINAL)
SELECT = np.array([0.,.010,.03,.045,.054,.070,.081,.090,.100,.114,.130,.150,.16])
JOINT = ("full","bare","point","level","swing","uniform")
MESH = {"low":(8,(152,6),(40,32)),"high":(24,(280,10),(80,72))}
GRID = dict(part=["tests","periods",*(f"tu_{i}_{mode}_{mesh}" for i,mode,mesh in
                   product(range(2),(*JOINT,"volume"),MESH)),
                  *(f"s_{i}_{j}_{mesh}" for i,j,mesh in product(range(6),range(3),MESH)),
                  *(f"f_{i}_{mesh}" for i,mesh in product(range(8),MESH))])


def run(k):
    if k=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_tu")
        z = unittest.TextTestRunner().run(tests)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    if k=="periods":
        return tu.periods()
    name,i,*other = k.split("_")
    n,gs,gf = MESH[other[-1]]
    i = int(i)
    if name=="f":
        return dict(loss=np.sum(t.layer(i,*gf,B,False,())["values"],axis=0).tolist())
    if name=="s":
        return t.d.tallies("corrected",i,int(other[0]),gs,B)
    mode = other[0]
    if mode=="volume":
        return dict(c=tu.simulate(i,n//2,mode,SELECT).tolist())
    return dict(c=tu.simulate(i,n,mode,B).tolist())


def instruments(items,mesh):
    table = {f"corrected_{i}_{j}_{mesh}":items[f"s_{i}_{j}_{mesh}"]
             for i,j in product(range(6),range(3))}
    data = t.d.matrix(table,"corrected",mesh)
    loss = np.sum([items[f"f_{i}_{mesh}"]["loss"] for i in range(8)],axis=0)
    pred,sd = t.analyse.published_transfer()
    base = np.array([[r[k] for k in ("observed","se","local_position_se")] for r in NOMINAL])
    target = np.r_[base[:,0],t.analyse.MEASURED-.000007,[q["G"]/tu.G0 for q in tu.TU]]
    half = 2*np.r_[np.hypot(base[:,1],base[:,2]),sd,[q["error"]/tu.G0 for q in tu.TU]]
    phases = np.vstack((data[:,0,None]-data[:,1:],pred-.000007-loss))
    couplings = {mode:np.array([items[f"tu_{i}_{mode}_{mesh}"]["c"] for i in range(2)])
                 for mode in JOINT}
    full = couplings["full"]
    check = np.array([items[f"tu_{i}_volume_{mesh}"]["c"] for i in range(2)])
    surface = couplings["bare"][:,np.searchsorted(B,SELECT)]
    expected = np.array([q["coefficient"] for q in tu.TU])
    diagnostics = dict(absolute={k:q[:,0].tolist() for k,q in couplings.items()},
                       raw_ppm=(1.e6*(full[:,0]/expected-1)).tolist(),
                       volume=check.tolist(),surface=surface.tolist(),
                       cross=float(np.max(abs(check-surface)/expected[:,None])))
    return phases,couplings,target,half,diagnostics


def matrix(p,curves):
    return np.vstack((p,curves/curves[:,0,None]))


def reading(pred,y,e):
    return dict(response=pred.tolist(),residual=(pred-y).tolist(),
                pull=(2*(pred-y)/e).tolist(),miss=np.flatnonzero(abs(pred-y)>e+1.e-8).tolist())


def fit(data,y,e,pick,grid,other):
    idx = np.searchsorted(B,grid)
    P = data[pick][:,idx]
    observed,half = y[pick],e[pick]
    # Scale each row by its experimental half width.
    z = P/half[:,None]
    rhs = observed/half
    a = linprog(np.ones(len(grid)),A_ub=np.vstack((z,-z)),b_ub=np.r_[rhs+1,1-rhs],
                method="highs",options=m.OPTS)
    if not a.success:
        assert a.status==2,a.message
        return dict(ok=False)
    sel = np.flatnonzero(a.x>0)
    weights = a.x[sel]
    response = data[:,idx[sel]]@weights
    cross = other[:,idx[sel]]@weights
    return dict(ok=True,strength=float(a.fun),mm=(grid[sel]*1000).tolist(),weights=weights.tolist(),
                fit=reading(response,y,e),check=reading(cross,y,e),
                abs_change=float(max(abs(cross-response))),
                excess=float(max(abs(response[pick]-observed)-half)))


def smooth(data,y,e,pick,grid):
    # Minimize the maximum local departure of the force from unity on radial bands.
    # A signed difference of shell responses gives each force band, even for torque.
    idx = np.searchsorted(B,grid)
    a = -np.diff(data[:,idx],axis=1)
    target = y-data[:,0]
    q = t.d.solve(a[pick]/e[pick,None],(target[pick]-e[pick])/e[pick],
                  (target[pick]+e[pick])/e[pick],"free")
    if q["ok"]:
        z = np.array(q["q"])
        q["reading"] = reading(data[:,0]+a@(z-1),y,e)
        del q["shift"]
        starts = np.r_[0,np.flatnonzero(abs(np.diff(z))>1.e-8)+1]
        q.update(knots_mm=(grid[starts]*1000).tolist(),values=z[starts].tolist())
        del q["q"]
    return q


def assess(items):
    checks = items["tests"]
    flags = [] if checks["ok"] else ["tests"]
    first,last = [instruments(items,key) for key in MESH]
    p,c,y,e,diag = last
    small = matrix(*[first[0],first[1]["full"]])
    primary = [*m.D["results"]["corrected"]["required"],24]
    data = matrix(p,c["full"])
    diff = np.max(abs(data-small),axis=1)
    if diag["cross"]>.004 or max(diff[:25])>2.e-5 or max(diff[25:])>.001:
        flags.append("integration")
    historical = {}
    for mode,coupling in c.items():
        z = matrix(p,coupling)
        witness = z[:,PICK]@np.array(FIRST["weights"])
        historical[mode] = dict(prior=reading(witness,y,e),tu_ppm=((witness[-2:]-y[-2:])*1.e6).tolist(),
                 near_ratio=z[-2:,np.searchsorted(B,SELECT)].tolist(),
                 refinement=np.max(abs(z[-2:]-matrix(first[0],first[1][mode])[-2:]),axis=1).tolist())
    fits = {}
    groups = {"atoms":primary,"first":[*primary,25],"second":[*primary,26],
              "joint":[*primary,25,26],"all":list(range(27))}
    for group,idx in groups.items():
        fits[group] = {}
        for step in (8,4,2,1):
            grid = BASE[::step]
            result = fit(data,y,e,idx,grid,small)
            if result["ok"] and result["excess"]>1.e-8:
                flags.append(group+"/excess")
            if step!=1 and result["ok"]:
                result = dict(ok=True,strength=result["strength"],mm=result["mm"])
            fits[group][str(step)] = result
    variants = {}
    for mode in JOINT:
        if mode!="full":
            variants[mode] = fit(matrix(p,c[mode]),y,e,groups["joint"],BASE,data)
    varied = {k:smooth(data,y,e,groups[k],COARSE) for k in ("atoms","joint","all")}
    return dict(tests=checks,flags=flags,periods=items["periods"],parameters=tu.TU,
                prior_settings=dict(mm=FIRST["mm"],weights=FIRST["weights"]),
                prior=historical,calibration=diag,coarse=first[-1],refine=diff.tolist(),
                original=reading(data[:,0],y,e),fits=fits,variants=variants,free=varied,
                groups=groups,target=y.tolist(),half=e.tolist(),radii_mm=(B*1000).tolist(),
                tu_ratio=data[-2:].tolist(),check_mm=(SELECT*1000).tolist())


def compare():
    parents,ids = collect("world-tu-run",GRID,lambda q:q["sources"]==SOURCES)
    z = assess({k:v["row"] for (k,),v in parents.items()})
    return dict(inputs=ids,sources=SOURCES,**z)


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
