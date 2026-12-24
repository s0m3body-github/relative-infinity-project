"""One stellar history, two observation channels, shared event labels."""
from functools import lru_cache
import sys
import unittest

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import binomtest

from gravity.orbits.s2_redshift import joint, fit
from gravity.orbits.s2_redshift.centre import dynamics as d
from rip_queue.progress import report
from rip_queue.science import evidence, verdict

BETA = {"add":0., "p25":.25, "m25":-.25, "p50":.5, "m50":-.5, "p100":1.}
PAIRS = (("gr","omit"),("add","p100"),("p25","m25"),("p50","m50"))
LAWS = sum(PAIRS,())
CASES = {k:{"primary":128, "flagged":128, "correlated":32}.get(k,8) for k in joint.CASES}
GRID = tuple((k,i) for k,n in CASES.items() for i in range(n))
SIZE = 32
C = fit.LIGHT


def clock(name,f,v2):
    if name=="gr":
        return f*np.sqrt(1-v2)
    if name=="omit":
        return np.ones_like(v2)
    a = 1/f-1
    b = 1/np.sqrt(1-v2)-1
    return 1/(1+a+b+2*BETA[name]*np.sqrt(a*b))


@lru_cache(maxsize=32)
def plane(p):
    return d.plane("alternating",p,2.e-12)


def orbit(p,t,*,at=None):
    # The alternating static exterior is a supplied common dynamical control.
    if at is None:
        at = plane(tuple(p[:5]))
    ci,cw,co = np.cos(np.deg2rad(p[5:]))
    si,sw,so = np.sin(np.deg2rad(p[5:]))
    Q = np.array([[so*cw+co*sw*ci,-so*sw+co*cw*ci],
                  [co*cw-so*sw*ci,-co*sw-so*cw*ci],[sw*si,cw*si]])
    q = p[0]*1.e6*fit.SOLAR_GM/C**2
    em = t.copy()
    def delay(z):
        return (Q[2]@z[:2]-2*q*np.log((np.hypot(*z[:2])-Q[2]@z[:2])/1000))/C
    for _ in range(7):
        em = t-delay(at(em))
    z = at(em)
    xyz,v = Q@z[:2],Q@z[2:]
    r = np.hypot(*z[:2])
    f,h,*_ = d.local("alternating",q/r)
    lens = 2*q/(r-xyz[2])
    emission = v[2]+lens*(v[2]-(z[0]*z[2]+z[1]*z[3])/r)
    return dict(em=em,rec=t,closure=em+delay(z)-t,f=f,
                v2=(h/(C*f))**2*np.sum(v**2,axis=0),
                sky=(-xyz[0]*(1+lens)/p[1],xyz[1]*(1+lens)/p[1]),slope=1+emission/C)


def read(record,name,relabel=False,wrong=False,*,clock_fn=clock):
    # u=asinh(t/5). dt/du is evaluated separately at emission and reception.
    tau = clock_fn(name,record["f"],record["v2"])
    if relabel:
        source,receiver = [5*np.cosh(np.arcsinh(record[k]/5)) for k in ("em","rec")]
        du = record["slope"]*source/receiver
        ratio = (source if wrong else receiver)*du/(tau*source)
    else:
        ratio = record["slope"]/tau
    return (*record["sky"],(ratio-1)*C*fit.KMS)


def fit_early(a,name,start,*,trajectory=orbit,clock_fn=clock):
    def residual(p,final=False):
        hist = trajectory(p,a.dates)
        ra,dec,v = read(hist,name,clock_fn=clock_fn)
        base = a.white(ra[:a.na],dec[:a.na],v[a.na:])
        coeff = np.linalg.lstsq(a.design,a.obs-base,rcond=None)[0]
        train = base + a.design@coeff
        delta = train-a.obs
        if not final:
            return delta
        t = a.dates[:a.na]
        x = ra[:a.na]+coeff[0]+coeff[1]*t
        y = dec[:a.na]+coeff[2]+coeff[3]*t
        vel = v[a.na:]+coeff[4]+a.nirc*coeff[5]
        held = np.r_[x[~a.a],y[~a.a],vel[~a.b]]
        check = [float(np.max(abs(read(hist,name,True,wrong,clock_fn=clock_fn)[2]-v))) for wrong in (False,True)]
        check.append(float(np.max(abs(hist["closure"]))))
        if check[0]>1.e-7 or check[2]>1.e-9 or not np.isfinite(held).all():
            raise ArithmeticError("event transport")
        return held,train,dict(orbit=p.tolist(),instrument=coeff.tolist(),chi=float(delta@delta),
            label_error_kms=check[0],wrong_clock_kms=check[1],closure_year=check[2])
    fit0 = least_squares(residual,start,bounds=fit.LIMITS,x_scale="jac",jac="3-point",
        diff_step=1.e-6,max_nfev=130,ftol=2.e-12,xtol=2.e-12)
    if not fit0.success or np.any(fit0.active_mask):
        raise ArithmeticError("unresolved fit")
    return residual(fit0.x,True)


def batch(pair,index,size=SIZE,*,laws=None,solver=fit_early):
    laws=PAIRS[pair] if laws is None else laws
    case,block = GRID[index]
    a = joint.configuration(case)
    L = np.linalg.cholesky(joint.covariance(a,case))
    # Same perturbations for every law. Blocks deliberately disjoint from Dec 16.
    noise = np.random.default_rng([19122026,block]).standard_normal((size,len(L))) @ L.T
    results = {}
    original = a.obs.copy()
    for pos,name in enumerate(laws):
        a.obs = original.copy()
        pred,train,base = solver(a,name,fit.START)
        errors = []
        check = base["label_error_kms"]
        for j,z in enumerate(noise):
            x,y,v = np.split(z,[a.na,2*a.na])
            a.obs = train+a.white(x,y,v)
            try:
                held,_,test = solver(a,name,base["orbit"])
                check = max(check,test["label_error_kms"])
                errors.append((held-pred-np.r_[x[~a.a],y[~a.a],v[~a.b]]).tolist())
            except ArithmeticError:
                errors.append(None)
            report(pos*size+j+1,len(laws)*size,"paired sky and spectrum fits")
        results[name] = dict(base=base,pred=pred.tolist(),errors=errors,worst=check)
    return dict(index=index,case=case,block=block,results=results)


def reduce(packets,pair,*,case_only=None,laws=None):
    laws=PAIRS[pair] if laws is None else laws
    # One complete calibration may finish before the others. Never score a
    # prefix of its bootstrap or silently mix in another calibration.
    if case_only is not None and case_only not in CASES:
        raise ValueError("unknown calibration")
    cases = CASES if case_only is None else {case_only: CASES[case_only]}
    by_id = {}
    for p,files in packets:
        i = int(p["block"])
        x = files["star.json"]
        if (i in by_id or x["index"]!=i or (x["case"],x["block"])!=GRID[i] or
            set(x["results"])!=set(laws)):
            raise ValueError("unpaired input")
        by_id[i] = x
    if set(by_id)!={i for i,(tag,_) in enumerate(GRID) if tag in cases}:
        raise ValueError("incomplete")
    out = {}
    for case,n in cases.items():
        a = joint.configuration(case)
        y = joint.observed(a)
        panel = dict(measured=y.tolist(),errors=np.r_[a.sx[~a.a],a.sy[~a.a],a.sv[~a.b]].tolist(),
                     covariance=joint.covariance(a,case)[np.ix_(np.r_[~a.a,~a.a,~a.b],np.r_[~a.a,~a.a,~a.b])].tolist())
        for name in laws:
            blocks = [by_id[i]["results"][name] for i,(tag,_) in enumerate(GRID) if tag==case]
            errors = [e for b in blocks for e in b["errors"]]
            if len(errors)!=n*SIZE:
                raise ValueError("lost refits")
            spread = np.ptp([b["pred"] for b in blocks],axis=0)
            delta = np.asarray(blocks[0]["pred"])-y
            info = dict(base=blocks[0]["base"],prediction=blocks[0]["pred"],residual=delta.tolist(),
                        missing=errors.count(None),worst_kms=max(b["worst"] for b in blocks),
                        spread=[float(max(spread[:-19])),float(max(spread[-19:]))],
                        n=len(errors),scored=False)
            if info["missing"]==0 and max(spread)<=.1:
                scores = joint.scores(delta,np.asarray(errors))
                j = scores["joint"]
                k = round(j["tail"]*(j["n_score"]+1)-1)
                interval = binomtest(k,j["n_score"]).proportion_ci()
                info.update(scored=True,passed=bool(j["tail"]>=.05),scores=scores,
                            conditional95=list(map(float,interval)))
            panel[name]=info
        out[case] = panel
    return out


if __name__=="__main__":
    tag,block = sys.argv[1:]
    pair = int(tag)
    if block=="test":
        from . import test_star
        tests = unittest.defaultTestLoader.loadTestsFromModule(test_star)
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("emitter and receiver")
        evidence("sample",batch(pair,0,1))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("progress-star-"+tag)
        evidence("star",dict(panels=reduce(packets,pair),inputs=hashes))
    else:
        evidence("star",batch(pair,int(block)))
    verdict("diagnostic")
