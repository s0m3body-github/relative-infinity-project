"""Recover only infeasible initializations. Independently test the far-delay noise."""
import json
from math import exp,sqrt
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.stats import chi2
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import sampling as s
from . import trials as t

OLD = json.loads((t.HERE/"sampling_results.json").read_bytes())
assert OLD["sources"]==s.SOURCES
FILES = ("sampling_results.json","refit.py","test_refit.py","refit.md")


def fit(x,y):
    def residual(z):
        a,b,centre,width = z
        return (a+b*np.exp(-.5*((x-centre)/width)**2))-y
    start = [.09,float(y.max()-.05),float(x[y.argmax()]),15.]
    bounds = ([0.,0.,-50.,.5],[.7,1.,50.,140.])
    result = least_squares(residual,np.clip(start,*bounds),bounds=bounds,
                           ftol=1.e-12,gtol=1.e-12,xtol=1.e-12)
    if not result.success:
        raise ValueError(result.message)
    return result.x


def tail(k,ratio):
    law = chi2(s.M-1)
    def exceed(x):
        a,b = law.sf(x),law.sf(ratio*x)
        return k*law.pdf(x)*(a**(k-1)-(a-b)**(k-1))
    value,err = quad(exceed,0.,np.inf,epsabs=1.e-13,epsrel=1.e-12)
    assert err<1.e-10
    return value


def far(n):
    x,y,_ = s.observations(n)
    mask = abs(x)>=(50 if n=="90" else 70)
    amp = y["box"][mask]
    k = len(amp)
    ratio = (amp.max()/amp.min())**2
    prob = tail(k,ratio)
    models = {}
    for model in s.MODELS:
        for centre in s.CENTRES:
            terms = s.response(n,model,centre)[mask]
            # For fixed phase the port fraction stays in d +/- this bound.
            d,zr,zi,gr,gi = terms.T
            radius = np.hypot(zr-d*gr,zi-d*gi)/(1-np.hypot(gr,gi))
            worst = float(s.M*sum((radius/.020)**2))
            models[model+"/"+centre] = dict(radius=radius.tolist(),lambda_max=worst,
                                          upper=prob+(1-prob)*(-np.expm1(-.5*worst)).item())
    return dict(delays=x[mask].tolist(),scatter=amp.tolist(),ratio=float(ratio),tail=prob,
                pooled_w=float(np.sqrt(np.mean(amp**2)/8)),responses=models,
                upper=max(p["upper"] for p in models.values()))


def replay(key,rows):
    n,model,centre = key.split("_")
    x,_,_ = s.observations(n)
    terms = s.response(n,model,centre)
    w = s.INFO[n]["grey"]["sample"]
    count = 0
    boundary = 0
    diff = 0.
    fixed = []
    for i,old in enumerate(rows):
        if not old["failed"]:
            fixed.append(old)
            continue
        rng = np.random.default_rng([23711269,int(n),i])
        shape = (s.SCANS,len(x),s.M)
        theta = rng.uniform(0.,2*np.pi,shape)[:s.FITS]
        y = np.sqrt(8)*(s.signal(terms,theta)+w*rng.normal(size=shape)[:s.FITS]).std(axis=2,ddof=1)
        lost = {j for j,msg in old["failed"] if "outside" in msg or "infeasible" in msg}
        assert lost==set(np.flatnonzero(y.max(axis=1)-.05>1.))
        assert len(lost)==len(old["failed"])
        first = next(j for j in range(s.FITS) if j not in lost)
        diff = max(diff,abs(fit(x,y[first])[-1]-old["times"][0]))
        extra = []
        for j in sorted(lost):
            ans = fit(x,y[j])
            extra.append(float(ans[-1]))
            boundary += int(ans[1]>.99999)
        count += len(extra)
        fixed.append(old|dict(failed=[],times=old["times"]+extra))
    updated = s.reduce_case(fixed,OLD["results"][key]["observed"])
    assert updated["valid"]==s.FITS*s.BATCHES and not any(updated["failed"])
    assert updated["stats"]==OLD["results"][key]["stats"]
    return dict(time=updated["time"],below=updated["below"],valid=updated["valid"],
                boundary=updated["boundary"],restored=count,restored_at_amplitude_limit=boundary,
                check=float(diff))


def evaluate():
    group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_refit")
    tests = unittest.TextTestRunner().run(group)
    flags = [] if tests.wasSuccessful() else ["tests"]
    data,ids = collect("world-trial-sampling-run",s.GRID,lambda r:r["sources"]==s.SOURCES)
    assert ids==OLD["inputs"]
    out = {}
    for key in OLD["flags"]:
        items = [data[f"{key}_{i}",]["row"] for i in range(s.BATCHES)]
        q = replay(key,items)
        if q["boundary"] or q["check"]>.00001:
            flags.append(key)
        out[key] = q
    return dict(sources=s.SOURCES|{name:sha(t.HERE/name) for name in FILES},inputs=ids,
                tests=tests.testsRun,flags=flags,repairs=out,restored=sum(a["restored"] for a in out.values()),
                far={n:far(n) for n in ("30","60","90")})


if __name__=="__main__":
    z = evaluate()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
