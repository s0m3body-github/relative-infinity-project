"""Exact ratio extrema, independent phase range test, and the original timing estimator."""
from itertools import product
from math import asin,pi,sqrt
import json
import unittest

import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import count
from ..transfer import ladder as l
from . import trials as t

HERE = t.HERE
OLD = json.loads((l.HERE/"ladder_results.json").read_bytes())
SHOTS = json.loads((HERE/"trials_results.json").read_bytes())
FILES = ("bounds.py","test_bounds.py","range.md","trials_results.json")
SOURCES = t.SOURCES|{k:sha(HERE/k) for k in FILES}|{"ladder_results.json":sha(l.HERE/"ladder_results.json")}
assert SHOTS["sources"]==t.SOURCES
assert sha(l.HERE/"ladder.py")==OLD["sources"]["ladder.py"]
CENTRES = (0,-3.5)


def phase(n,dt):
    return n*l.K/2*1.e-9*dt


def mass(c,a,b,k):
    if c<=k*b:
        return 1.
    return min(1.,sqrt((1+a)/(1-a))*2/pi*asin(sqrt(k*b/c)))


def chance(m,c,a,b,k):
    return min(1.,m*mass(c,a,b,k)**(m-1))


def enclose(d,z,g,v,n,dt):
    theta = max(abs(phase(n,dt-centre)) for centre in CENTRES)
    lower = float(z@(1.-.5*(theta*v)**2))
    amp = float(np.sum(abs(g)))
    return 2*max(0.,lower-d*amp),amp


def signal(d,z,g,steps):
    e = np.exp(2j*pi*np.arange(steps)/steps)
    p = (d+(e*z).real)/(1+(e*g).real)
    return dict(sigma8=float(p.std())*sqrt(8),mean=float(p.mean()),
                range=l.contrast(d,1.,z,g),modulation=abs(g))


def exposure(d,z,g,v,n,u,steps):
    e = np.exp(1j*phase(n,u)*v)
    a,b = complex(z@e),complex(g@e)
    return signal(d,a,b,steps)|dict(terms=[d,a.real,a.imag,b.real,b.imag])


def each(matrix,width,mode,res,n):
    v,s,q,ar,ai,br,bi,cr,ci,*survival = matrix.T
    a,b,c = ar+1j*ai,br+1j*bi,cr+1j*ci
    stay = np.ones_like(v) if n==2 else survival[count.ORDERS.index(n)-1]
    w = s*np.gradient(v)*np.exp(-.5*(v/width)**2)*q**(n-1)*stay**2
    ds,dt,zs,zt = l.ports(a,b,c)
    w /= w@dt
    d,z,g = float(w@ds),zs*w,zt*w
    k = str(n)
    steps = 128 if res=="lo" else 256
    peak = exposure(d,z,g,v,n,0.,steps)["range"]
    original = OLD["readings"][f"{mode}/{res}/{width}"]["orders"][k]["contrast"]["predicted"]
    grey,red = SHOTS["shots"][k]
    info = SHOTS["summary"][k]
    lo,hi = info["grey"]["mean_interval"]
    gain = max((1-lo)/lo,hi/(1-hi))
    m = len(red["p"])
    R = info["red"]["range"]+.0001
    lower,amplitude = enclose(d,z,g,v,n,red["delay"])
    bound = dict(min_contrast=lower,max_modulation=amplitude,gain_factor=gain,
                 equal=chance(m,lower,amplitude,R,1.),gain=chance(m,lower,amplitude,R,gain))
    goal = SHOTS["published"][k]["contrast"]["value"]
    assert goal<peak
    factor = brentq(lambda f:l.contrast(d,1.,f*sum(z),f*sum(g))-goal,0.,1.)
    out = dict(replay=abs(peak-original),peak=peak,conditional_factor=factor,bound=bound)
    for centre in CENTRES:
        for name,f in (("original",1.),("conditional",factor)):
            def read(u):
                return exposure(d,z*f,g*f,v,n,u-centre,steps)
            r,off = read(red["delay"]),read(grey["delay"])
            if name=="original":
                assert r["range"]>=lower-1.e-10 and r["modulation"]<amplitude+1.e-10
            pred = dict(red=r,grey=off,
                        fixed_range_bound=chance(m,r["range"],r["modulation"],R,1.))
            if n!=2:
                delays = np.array([a["delay"] for a in SHOTS["scans"][k]])
                values = [read(u) for u in delays]
                observed = np.array([a["box"] for a in SHOTS["scans"][k]])
                scatter = np.array([np.hypot(info["grey"]["scatter"],a["sigma8"]) for a in values])
                fit = t.curve(delays,scatter,"printed",None)
                pred.update(time=count.compare(fit["time"],SHOTS["published"][k]["time"]),
                            centre=fit["centre"],floor=fit["floor"],
                            scan_rms=float(np.mean((scatter-observed)**2)**.5),
                            response=[a["terms"] for a in values],
                            scatter=scatter.tolist(),residual=(scatter-observed).tolist())
            out[f"{centre}/{name}"] = pred
    return out


def evaluate():
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_bounds"))
    flags = [] if tests.wasSuccessful() else ["tests"]
    data,ids = collect("world-ladder-run",l.GRID,lambda r:r["sources"]==OLD["sources"])
    assert ids==OLD["inputs"]
    rows = {k:r["row"] for (k,),r in data.items()}
    scans = {}
    replay = 0.
    for mode in l.MODES:
        for res in ("lo","hi"):
            a = np.concatenate([np.array(rows[f"{mode}_{res}_{i}"]["matrix"]) for i in range(l.CHUNKS)])
            assert np.array_equal(a[:,0],l.velocities(res))
            for w,n in product(count.WIDTHS,t.DELAYS):
                item = each(a,w,mode,res,n)
                replay = max(replay,item["replay"])
                scans.setdefault(f"{n}/{mode}/{w}",{})[res] = item
    if replay>1.e-10:
        flags.append("peak replay")
    overview = {}
    def band(seq):
        xs = list(seq)
        return [min(xs),max(xs)]
    for n in t.DELAYS:
        alln = [s for k,s in scans.items() if k.startswith(f"{n}/")]
        report = {key:band(r["hi"]["bound"][key] for r in alln)
                  for key in ("min_contrast","max_modulation","equal","gain","gain_factor")}
        report["refine_contrast"] = max(abs(r["hi"]["bound"]["min_contrast"]-r["lo"]["bound"]["min_contrast"]) for r in alln)
        for centre,name in product(CENTRES,("conditional","original")):
            key = f"{centre}/{name}"
            p = [s["hi"][key] for s in alln]
            sub = {group:band(q[group]["range"] for q in p) for group in ("red","grey")}
            sub["refine_off"] = max(abs(s["hi"][key]["grey"]["range"]-s["lo"][key]["grey"]["range"]) for s in alln)
            if n!=2:
                sub["fits"] = band(q["time"]["predicted"] for q in p)
                sub["passes"] = sum(abs(q["time"]["pull"])<=2 for q in p)
                sub["time_change"] = max(abs(s["hi"][key]["time"]["predicted"]-
                                             s["lo"][key]["time"]["predicted"]) for s in alln)
                if sub["time_change"]>.08:
                    flags.append(f"{n}/{key}")
            report[key] = sub
        overview[n] = report
    return dict(inputs=ids,sources=SOURCES,history=OLD["sources"],flags=flags,tests=tests.testsRun,
                maximum_peak_error=replay,overview=overview,results={k:z["hi"] for k,z in scans.items()})


if __name__=="__main__":
    z = evaluate()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
