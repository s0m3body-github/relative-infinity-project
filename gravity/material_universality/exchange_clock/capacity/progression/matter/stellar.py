"""Two material actions, same arrival convention, matched stellar observations."""
from functools import lru_cache, partial
import math
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from .. import star, clock_transfer
from . import action

PAIR=("add","smooth")


@lru_cache(maxsize=32)
def plane(name,p,rtol):
    return star.d.plane("alternating",p,rtol,material=partial(action.flow,name))


def history(name,p,t,*,rtol=2.e-12):
    return star.orbit(p,t,at=plane(name,tuple(p[:5]),rtol))


def solve(a,name,start,rtol=2.e-12):
    return star.fit_early(a,name,start,trajectory=partial(history,name,rtol=rtol),
                          clock_fn=action.rate)


def invariants(name,p,rtol):
    # Include the pericentre seasons as well as uniform samples of the whole orbit.
    t=np.r_[np.linspace(-6.,20.,521),np.linspace(17.9,18.9,201)]
    x,y,v,w=plane(name,tuple(p[:5]),rtol)(t)
    u=p[0]*1.e6*star.fit.SOLAR_GM/(star.C**2*np.hypot(x,y))
    s=(v*v+w*w)/star.C**2
    _,_,M,E=np.array([action.flow(name,a,b) for a,b in zip(u,s)]).T
    j=M*(x*w-y*v)
    return dict(energy_drift=float(np.ptp(E)),angular_fraction=float(np.ptp(j)/abs(j[0])))


def lithium():
    # Normalized laser product G=1/(1+(f-1)*T^p), T=1-1/gamma.
    m=clock_transfer
    out={}
    for site,q in zip(("Heidelberg","Darmstadt"),m.drift.instruments(0,0,0,0)[:2]):
        def term(key):
            y=q[key]
            return 2*math.sinh(y/2)**2/math.cosh(y)
        c=-m.A/(1+m.A)
        row={}
        for law,power in (("gr",0),("add",1),("smooth",2)):
            prediction=1.e9*c*(term("y0")**power-term("y1")**power)/(1+c*term("y1")**power)
            if law in ("gr","add") and abs(prediction-m.predict(q,m.A,law))>1.e-10:
                raise ArithmeticError("different laser convention")
            row[law]=m.clocks.reading(prediction,q["observed"],q["sigma"])
        out[site]=row
    return out


def checks():
    from . import test_action, test_stellar
    from .. import test_clock_transfer, test_star, test_composition
    from simulator import test_falling_exchange
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
            for m in (test_action,test_stellar,test_star,test_composition,test_clock_transfer,
                      test_falling_exchange))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("emission and action controls")


def pilot(case):
    a=star.joint.configuration(case)
    out={}
    for name in action.LAWS:
        held,train,base=solve(a,name,star.fit.START)
        p=np.array(base["orbit"])
        fine,_,finebase=solve(a,name,star.fit.START,rtol=2.e-13)
        delta=fine-held
        check=invariants(name,p,2.e-12)
        record=history(name,p,a.dates)
        # Keep the new history fixed while reading its light using each clock.
        changed={model:float(max(abs((star.read(record,model,clock_fn=action.rate)[2]-
                    star.read(record,name,clock_fn=action.rate)[2])[a.na:][~a.b])))
                 for model in action.LAWS}
        out[name]=dict(base=base,held=held.tolist(),residual=(held-star.joint.observed(a)).tolist(),
                  refined_chi=finebase["chi"],refit_mas=float(max(abs(delta[:-19]))),
                  refit_kms=float(max(abs(delta[-19:]))),clock_only_max_kms=changed,
                  invariants=check)
    return dict(case=case,fits=out,lithium=lithium())


def match_lasers(a,b):
    """Keep inputs and decisions exact. Permit up to 32 last-bit steps in derived values."""
    worst=0.
    if set(a)!=set(b) or set(a)!={"Heidelberg","Darmstadt"}:
        raise ValueError("laboratories")
    for site in a:
        if set(a[site])!=set(b[site]) or set(a[site])!=set(action.LAWS):
            raise ValueError("material law")
        for name,x in a[site].items():
            y=b[site][name]
            if x.keys()!=y.keys() or any(x[k]!=y[k] for k in ("observed","sigma","pass")):
                raise ValueError("laser measurement or decision")
            for k in ("predicted","signed","z"):
                step=max(math.ulp(x[k]),math.ulp(y[k]))
                if not abs(x[k]-y[k])<=32*step or not math.isfinite(step):
                    raise ValueError("laser prediction differs")
                worst=max(worst,abs(x[k]-y[k])/step)
    return worst


def precision(packets):
    results={}
    lasers=lithium()
    steps={}
    for p,files in packets:
        rec=files["pilot.json"]
        panel=p["panel"]
        if panel in results or panel!=rec["case"] or set(rec["fits"])!=set(action.LAWS):
            raise ValueError("precision panel")
        steps[panel]=match_lasers(lasers,rec["lithium"])
        results[panel]=rec["fits"]
    if set(results)!=set(star.CASES):
        raise ValueError("missing precision controls")
    worst={key:max(row[key] for group in results.values() for row in group.values())
           for key in ("refit_mas","refit_kms")}
    return dict(panels=results,lithium=lasers,worst=worst,roundoff_ulps=steps,
                stable=max(worst.values())<=.1)


if __name__=="__main__":
    arg=sys.argv[1]
    if arg=="precision":
        from rip_queue.parallel_reductions import parents
        checks()
        packets,hashes=parents("progress-motion-precision")
        evidence("precision",dict(**precision(packets),inputs=hashes))
    elif arg=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("progress-motion")
        checks()
        panels=star.reduce(packets,None,laws=PAIR)
        evidence("motion",dict(panels=panels,inputs=hashes,lithium=lithium()))
    elif arg in star.CASES:
        checks()
        evidence("pilot",pilot(arg))
    else:
        evidence("star",star.batch(None,int(arg),laws=PAIR,solver=solve))
    verdict("diagnostic")
