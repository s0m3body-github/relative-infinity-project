"""Inject a companion velocity, retaining the shared Gemini residuals."""
from collections import Counter
import sys
from unittest.mock import patch

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

from . import surface as d,refit as old,ratio as r
from .ratio import HERE

SOURCE=dict(refit=old.SOURCE,optics=d.SOURCE,files={k:sha(HERE/k) for k in
            ("inject.py","test_inject.py","inject.md")})
GRID=dict(geometry=[5,7],speed=[332,342,312],draw=list(range(65)))
METHODS=dict(matched=(95,{}),sync=(100,{}),harmonic=(95,dict(extra=True)),
             darkening=(95,dict(gdc=.60)))
CUTS={312:[322],332:[322,337],342:[337]}


def noise(cycles,draw):
    if draw==0:
        return np.zeros(len(cycles)),0.
    unique,index=np.unique(cycles,return_inverse=True)
    rng=np.random.default_rng(22122600+draw)
    return rng.choice([-1.,1.],len(unique))[index],float(rng.normal())


def synthetic(g,geometry,speed,draw,radius):
    data,native=old.profile.calibration(g,"nominal",radius,"roche")
    params=r.fits.variant("nominal","roche")
    th=np.array(native["theta"])
    res,coef=data.evaluate(th,native["k2"],params)
    cost=res@res+((th[9]-data.rv_centre)/data.rv_sd)**2
    if abs(cost-native["chi2"])>1.e-4 or len(res)!=690 or data.rv_sd!=5:
        raise ArithmeticError("archived residual replay")
    rec=next(x for x in r.s.RECORDS if x["fold"]=="all" and
             x["name"]==f"nominal/{geometry}/roche")
    theta=np.array(rec["theta"])
    theta[9]=old.CENTRE
    theta[8]=r.delay(theta[9],speed)
    mask=data.use
    signs,z=noise(data.cycle[mask],draw)
    with d.surface(g,(95,95)):
        y=data.design_matrix(theta,speed,params)@coef
    y[mask]+=data.sd[mask]*res*signs*np.sqrt(len(res)/native["dof"])
    data.y=y
    data.rv_centre=old.CENTRE+data.rv_sd*z
    return data,params,dict(theta=theta.tolist(),primary=data.rv_centre,
                            cycles=len(np.unique(data.cycle[mask])),replay=float(cost))


def recover(g,data,params,method):
    spin,update=METHODS[method]
    start=dict(theta=g.START.copy(),k2=331.1)
    with d.surface(g,(spin,spin)):
        th,k,status=old.fit(g,data,{**params,**update},start,"blind","circular","loose")
    if not np.isfinite([k,*th,status["objective"]]).all():
        raise ArithmeticError("nonfinite solution")
    return dict(k2=k,k1=float(th[9]),theta=th.tolist(),solver=status)


def trial(g,geometry,speed,draw):
    fits,meta={},{}
    previous=None
    for radius in (5,7):
        data,params,info=synthetic(g,geometry,speed,draw,radius)
        ids=(data.names[data.use].tolist(),data.cycle[data.use].tolist(),data.rv_centre)
        if previous is not None and previous!=ids:
            raise ArithmeticError("unpaired Gemini inputs")
        previous=ids
        meta[str(radius)]=info
        for method in METHODS:
            fits[f"{radius}/{method}"]=recover(g,data,params,method)
    return dict(meta=meta,fits=fits)


def decision(x,speed,cut):
    if x is None:
        return "failed"
    if x==cut:
        return "tie"
    return "correct" if (x-cut)*(speed-cut)>0 else "wrong"


def quantiles(xs):
    return np.quantile(xs,[.025,.5,.975]).tolist() if xs else None


def paired(a,b):
    diffs=[v-u for u,v in zip(a,b) if u is not None and v is not None]
    return dict(n=len(diffs),quantiles=quantiles(diffs),positive=sum(x>0 for x in diffs))


def score():
    data,ids=collect("j0651-inject-trials",GRID,lambda v:v["sources"]==SOURCE)
    n=r.tests("test_inject")
    groups,apertures,response={},{},{}
    for geo in GRID["geometry"]:
        values={}
        for speed in GRID["speed"]:
            fits=[data[geo,speed,i]["row"]["fits"] for i in GRID["draw"]]
            for label,control in fits[0].items():
                rows=[f[label] for f in fits[1:]]
                x=[row["k2"] if row["solver"]["success"] else None for row in rows]
                values[speed,label]=x
                groups[f"{geo}/{speed}/{label}"]=dict(
                    noiseless=control,noiseless_error=control["k2"]-speed,
                    failed=x.count(None),boundary=sum(bool(y["solver"]["at_bound"]) for y in rows),
                    errors=quantiles([v-speed for v in x if v is not None]),
                    decisions={cut:dict(Counter(decision(v,speed,cut) for v in x))
                               for cut in CUTS[speed]})
            for method in METHODS:
                apertures[f"{geo}/{speed}/{method}"]=paired(
                    values[speed,"5/"+method],values[speed,"7/"+method])
        for label in fits[0]:
            response[f"{geo}/{label}"]=paired(values[332,label],values[342,label])
    return dict(inputs=ids,sources=SOURCE,tests=n,groups=groups,
                seven_minus_five=apertures,high_minus_low=response)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="trials":
        par=dict(zip(GRID,map(int,args),strict=True))
        g=r.fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("clock leakage")), \
             patch.object(r,"magnitude",side_effect=AssertionError("clock leakage")):
            row=trial(g,**par)
        evidence("reading",dict(parameters=par,sources=SOURCE,row=row))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
