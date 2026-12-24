"""Test one signed inequality on a continuum of spherical spreads."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import mixture as m
from . import tu,tables

HERE = Path(__file__).parent
FILES = ("bound.md","bound.py","test_bound.py","tables_results.json","tu_results.json")
SOURCES = m.SOURCES|tables.SOURCES|{k:sha(HERE/k) for k in FILES}
MESH = {"low":(8,3200,(176,6),1400),"high":(24,12800,(288,12),4096)}
MODES = ("full","bare","level","swing")
HISTORIES = m.transfer.d.MODES
RANGES = ((0.,.068),(.068,.080),(.080,.160),(.160,1.024))
GRID = dict(part=["tests",*tables.GROUP,*(f"tu_{i}_{mode}_{mesh}" for i,mode,mesh in
                  product(range(2),MODES,MESH)),*(f"s_{mode}_{mesh}" for mode,mesh in
                  product(HISTORIES,MESH))])
TOLERANCE = 2.e-8


def support(i):
    q = tu.TU[i]
    z = max(abs(h-q["pendulum"]) for h in q["heights"])
    return float((np.hypot(q["sep"]/2,z)+max(q["diameter"])/2)*.001+
                 np.linalg.norm(tu.LENGTHS)/2)


def enclose(r,w,v,R,b):
    # Positive weights take the left Q and negative ones take the right Q.
    a = tu.profile(r,np.maximum(w,0.),R,b)
    c = tu.profile(r,np.minimum(w,0.),R,b)
    h = tu.profile(r,v,R,b,True)
    bound = np.sum(abs(v)*3*r/(2*R*R*(r-R)))
    return a[:-1]+c[1:]+np.maximum(h[:-1],h[1:])+bound*np.diff(b)/2


def instrument(i,n,mode,b,angle=0.):
    if mode=="swing":
        vals = [(np.sin(x)**2/3,instrument(i,n,"full",b,.003*np.cos(x)))
                for x in np.pi*np.arange(1,6)/6]
        return tuple(sum(w*a[k] for w,a in vals) for k in (0,1))
    q = tu.TU[i]
    rot = tu.rotation(q,angle,mode=="level")
    p,flow,coat = tu.surfaces(n,rot)
    if mode=="bare":
        coat = np.zeros_like(flow)
    else:
        p = np.vstack((p,tu.CHIPS[:,:3]*.001@rot))
        flow = np.r_[flow,np.zeros(3)]
        coat = np.r_[coat,tu.CHIPS[:,3]*1.e-8]
    x,y,z = p.T
    result = np.zeros(len(b)-1)
    original = 0.
    for j,side in enumerate((-1,1)):
        D = side*q["sep"]*.0005
        R = q["diameter"][j]*.0005
        dz = z-(q["heights"][j]-q["pendulum"])*.001
        for sign,X,Y in ((1,D,0.),(-1,0.,D)):
            a = q["mass"][j]*.001*sign/tu.INERTIA
            r = np.sqrt((x-X)**2+(y-Y)**2+dz**2)
            h,c = x*X+y*Y,y*X-x*Y
            w = a*(flow*c/r**3+coat*(h/r**3-3*c*c/r**5))
            v = a*coat*c*c/r**4
            result += enclose(r,w,v,R,b)
            original += w.sum()
    return float(original),result


def torsion(i,mode,mesh):
    n,count,_,_ = MESH[mesh]
    b = np.arange(count+1)*(.16/count)
    t0,values = instrument(i,n,mode,b)
    regions = []
    for left,right in RANGES[:-1]:
        a,z = (round(v/.16*count) for v in (left,right))
        assert abs(b[a]-left)<1.e-13 and abs(b[z]-right)<1.e-13
        key = a+values[a:z].argmax()
        regions.append(dict(upper=float(values[key]/t0)+TOLERANCE,
                            at_mm=(b[key:key+2]*1000).tolist()))
    assert support(i)<.16 and t0>0
    regions.append(dict(upper=0.))
    return dict(response=t0,regions=regions,maximum_distance=support(i))


def stanford(mode,mesh):
    _,_,params,n = MESH[mesh]
    d = m.transfer.d
    base = m.D["results"][mode]["phase"][21]
    regions = [dict(lower=base-m.ROUND)]
    for left,right in RANGES[1:]:
        g = np.linspace(1/left,1/right,n+1)
        b = 1/np.r_[2*g[0]-g[1],g,2*g[-1]-g[-2]]
        row = d.tallies(mode,5,1,params,b)
        assert abs(base-row["newton"])<1.e-8
        c = d.tallies(mode,5,1,params,b,True)
        diff = np.diff(c["prefix"],n=2)
        assert min(diff)>-m.ROUND
        phase = base-np.array(row["prefix"][1:-1])
        pad = m.guard(np.array(c["prefix"]))
        lo = np.minimum(phase[:-1],phase[1:])-pad
        k = int(lo.argmin())
        regions.append(dict(lower=float(min(lo)),knot=float(min(phase)),
                            max_pad=float(max(pad)),at_mm=(b[k+1:k+3]*1000).tolist()))
    return dict(regions=regions)


def cuts(k):
    t,p,near,dates = tables.data(k)
    n = len(t)//2
    target = tables.GROUP[k][2]
    all_rows = []
    for start in range(n-1):
        for stop in range(start+2,n+1):
            sl = slice(2*start,2*stop)
            v = tu.aba(tables.omega(p[sl]),t[sl],near[sl])
            value = float(v.mean())
            row = dict(first=dates[sl][0],last=dates[sl][-1],n=stop-start,contrast=value,
                       residual=value-target,se=float(v.std(ddof=1)/np.sqrt(stop-start)))
            all_rows.append(row)
    return dict(original=all_rows[n-2],target=target,all=all_rows,
                closest=min(all_rows,key=lambda q:abs(q["residual"])),
                closest_suffix=min((q for q in all_rows if q["last"]==dates[-1]),
                                   key=lambda q:abs(q["residual"])))


def run(k):
    if k=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_bound")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    if k in tables.GROUP:
        return cuts(k)
    key,*args = k.split("_")
    if key=="s":
        return stanford(*args)
    return torsion(int(args[0]),*args[1:])


def compare():
    parents,ids = collect("world-curvature-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in parents.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    series = {k:rows.pop(k) for k in tables.GROUP}
    records = json.loads((HERE/"tables_results.json").read_text())["results"]
    obs = m.D["standard"]["nominal"][21]
    top = float(obs["observed"]+2*np.hypot(obs["se"],obs["local_position_se"]))
    results = {}
    for i,mesh,mode in product(range(2),MESH,MODES):
        t = rows[f"tu_{i}_{mode}_{mesh}"]
        cal = tu.TU[i]
        readings = records[("I","II")[i]]
        conventional = (cal["G"]-2*cal["error"])/tu.G0
        printed = ((readings["time"][0]-2*cal["statistical"])*tu.CORRECTION*1.e5/
                   cal["coefficient"]/tu.G0)
        absolute = printed*cal["coefficient"]/t["response"]
        examples = dict(conventional=conventional,printed=printed,absolute=absolute)
        for history in HISTORIES:
            s = rows[f"s_{history}_{mesh}"]
            slope = .350 if history=="corrected" else .340
            paired = [u["lower"]-slope*v["upper"] for u,v in zip(s["regions"],t["regions"])]
            gap = {k:float(slope*z-top) for k,z in examples.items()}
            key = f"{i}_{mode}_{mesh}_{history}"
            results[key] = dict(margins=paired,slope=slope,tu_min=examples,excess=gap,
                                excludes=bool(min(paired)>0 and min(gap.values())>0))
            if history=="corrected" and not results[key]["excludes"]:
                flags.append(key)
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,regions=RANGES,
                controls=series,mesh=MESH,bounds=rows,stanford_upper=top,results=results)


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
