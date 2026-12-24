"""Separate rotation of an optical surface from rotation of the stored return."""
from contextlib import contextmanager
from functools import lru_cache,partial
import sys
from unittest.mock import patch

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import harmonic as b
from .harmonic import r,HERE

SPINS=dict(original=(100,100),primary=(95,100),secondary=(100,95),both=(95,95),
           near=(99,99),slow=(90,90))
SOURCE=dict(previous=b.SOURCE,files={k:sha(HERE/k) for k in
            ("surface.py","test_surface.py","surface.md","harmonic.json")})
GRID=dict(index=list(range(80)))


@lru_cache(maxsize=256)
def template(original,ellc,spins,*args):
    # Reuse the unchanged quadrature normalization in an isolated worker.
    f=partial(ellc.fluxes,rotfac_1=spins[0]/100,rotfac_2=spins[1]/100)
    with patch.object(ellc,"fluxes",f):
        return original(*args)


@contextmanager
def surface(g,spins):
    bound=partial(template,g.templates.__wrapped__,g.ellc,tuple(spins))
    with patch.object(g,"templates",bound):
        yield


def harmonic(y):
    return float(2*np.mean(y*np.cos(4*np.pi*np.arange(len(y))/len(y))))


def coefficient(g,theta,k,params):
    r1,r2,inc=theta[:3]
    steps=params.get("steps",512)
    phase=np.arange(steps)/steps
    out=[]
    for band,L in zip(("g","r"),theta[3:5]):
        a,c=g.templates(r1,r2,inc,theta[9]/k,band,"roche",steps,
                        params.get("grid","sparse"),.36)
        flux=(1-L)*a[0][:-1]+L*np.interp((phase-theta[8]/g.P)%1,
                                          np.arange(steps+1)/steps,c[0])
        out.append(harmonic(flux))
    return out


def trial(g,index):
    rec=b.HELD[index]
    data,held,params,meta=r.instrument(g,rec)
    points=b.INPUT[rec["name"],rec["fold"]]["points"]
    residuals,terms={},{}
    for config,spin in SPINS.items():
        with surface(g,spin):
            for pair in ("original","transport"):
                p=points[pair]
                for clock in b.DELAYS:
                    theta=rec["theta"].copy()
                    if clock=="circular":
                        theta[8]=p["delay"]
                    tag="/".join([clock,config,pair])
                    vals=r.residual(data,held,params,theta,p["k2"])
                    if tag=="fit/original/original" and abs(vals@vals-rec["loss"])>1.e-5:
                        raise ArithmeticError("synchronous replay")
                    terms[tag]=coefficient(g,theta,p["k2"],params)
                    residuals[tag]=vals.tolist()
    return dict(name=rec["name"],fold=rec["fold"],meta=meta,res=residuals,terms=terms)


def compare(rows):
    sample=r.join(rows)
    out={}
    for clock in b.DELAYS:
        def key(v,speed):
            return "/".join([clock,v,speed])
        def gap(v):
            return sample[-1][key(v,"transport")]**2-sample[-1][key(v,"original")]**2
        for v in SPINS:
            stats=dict(speed=r.paired(sample,key(v,"original"),key(v,"transport")))
            if v!="original":
                for pair in ("original","transport"):
                    stats[pair]=r.paired(sample,key("original",pair),key(v,pair))
                diff=r.common.paired(gap(v)-gap("original"),*sample[:2])
                diff.pop("by_cycle")
                stats["interaction"]=diff
            def change(pair,other):
                return np.array([z["terms"][key(v,pair)] for z in rows])-np.array(
                    [z["terms"][key("original",other)] for z in rows])
            stats["mean_surface_cos2"]=change("original","original").mean(axis=0).tolist()
            stats["mean_joint_cos2"]=change("transport","original").mean(axis=0).tolist()
            out[clock+"/"+v]=stats
    return out


def score():
    data,ids=collect("j0651-surface-trials",GRID,lambda v:v["sources"]==SOURCE)
    n=r.tests("test_surface")
    rows=[data[i,]["row"] for i in GRID["index"]]
    groups={name:compare([v for v in rows if v["name"]==name])
            for name in sorted({v["name"] for v in rows})}
    if len(groups)!=20:
        raise ArithmeticError("grid")
    old=b.json.loads((HERE/"harmonic.json").read_bytes())["groups"]
    for name,q in groups.items():
        term="none" if name.endswith("/roche") else "cos2"
        for clock in b.DELAYS:
            if abs(q[clock+"/original"]["speed"]["total"]-
                   old[name][clock+"/"+term]["speed"]["total"])>1.e-5:
                raise ArithmeticError("paired residuals changed")
    return dict(inputs=ids,sources=SOURCE,tests=n,groups=groups)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="trials":
        i=int(args[0])
        g=r.fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("clock leakage")):
            row=trial(g,i)
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=row))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
