"""Hold the velocities, shape and times while changing the brightness columns."""
import json
import sys
from unittest.mock import patch
import numpy as np

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import ratio as r
from .ratio import HERE,fits

SOURCE=dict(previous=r.SOURCE,files={k:sha(HERE/k) for k in
            ("ratio.json","harmonic.py","test_harmonic.py","harmonic.md")})
HELD=[rec for rec in r.s.RECORDS if rec["fold"]!="all"]
INPUT={(v["name"],v["fold"]):v for v in json.loads((HERE/"ratio.json").read_bytes())["rows"]}
GRID=dict(index=list(range(len(HELD))))
VARIANTS=("none","shared","cos2","sin2","cos3","cos4")
DELAYS=("fit","circular")


def mode(phase,width,n,sine=False):
    f=np.sin if sine else np.cos
    return f(2*np.pi*n*phase)*np.sinc(n*width)


def fit(base,extra,y,sd,use):
    matrix=np.column_stack([base,extra])
    coef,_,rank,_=np.linalg.lstsq(matrix[use]/sd[use,None],y[use]/sd[use],rcond=None)
    if rank!=len(coef):
        raise ArithmeticError("rank deficient")
    return coef


def forecast(rec,g):
    data,held,params,meta=r.instrument(g,rec)
    params=dict(params,extra=False)
    points=INPUT[rec["name"],rec["fold"]]["points"]
    theta=np.array(rec["theta"])
    p=data.phase-theta[5:8][data.night]/g.P
    colour=np.stack([data.filter==b for b in ("g","r")],axis=1)
    terms=dict(none=np.empty((len(p),0)),shared=mode(p,data.width,2)[:,None])
    for key in VARIANTS[2:]:
        terms[key]=mode(p,data.width,int(key[-1]),key.startswith("sin"))[:,None]*colour
    res,coeff={},{}
    for name in r.PAIRS:
        point=points[name]
        if theta[9]!=point["k1"]:
            raise ValueError("primary speed")
        for clock in DELAYS:
            theta[8]=rec["theta"][8] if clock=="fit" else point["delay"]
            M=data.design_matrix(theta,point["k2"],params)
            for key,extra in terms.items():
                coef=fit(M,extra,data.y,data.sd,data.use)
                prediction=np.column_stack([M,extra])[held]@coef
                value=(data.y[held]-prediction)/data.sd[held]
                if not np.isfinite(value).all():
                    raise ArithmeticError("held prediction")
                if key=="cos2":
                    check=r.residual(data,held,dict(params,extra=True),theta,point["k2"])
                    np.testing.assert_allclose(check,value,rtol=0.,atol=1.e-8)
                if name=="original" and clock=="fit" and key==(
                        "cos2" if rec["name"].endswith("/free_modulation") else "none"):
                    if abs(value@value-rec["loss"])>1.e-5:
                        raise ArithmeticError("archived optical prediction")
                tag="/".join([clock,key,name])
                res[tag]=value.tolist()
                coeff[tag]=coef[M.shape[1]:].tolist()
    return dict(name=rec["name"],fold=rec["fold"],meta=meta,res=res,coeff=coeff)


def compare(rows):
    sample=r.join(rows)
    out={}
    for clock in DELAYS:
        def key(v,law):
            return "/".join([clock,v,law])
        def gap(v):
            return sample[-1][key(v,"transport")]**2-sample[-1][key(v,"original")]**2
        for v in VARIANTS:
            costs={}
            for tag,left,right in (("speed",(v,"original"),(v,"transport")),
                                   ("emission",(v,"transport"),(v,"frozen")),
                                   ("gr",(v,"prompt"),(v,"transport"))):
                costs[tag]=r.paired(sample,key(*left),key(*right))
            if v!="none":
                for law in ("original","transport"):
                    costs[law]=r.paired(sample,key("none",law),key(v,law))
                costs["combined"]=r.paired(sample,key("none","original"),key(v,"transport"))
                change=r.common.paired(gap(v)-gap("none"),*sample[:2])
                change.pop("by_cycle")
                costs["interaction"]=change
            out[clock+"/"+v]=costs
    return out


def score():
    data,ids=collect("j0651-harmonic-trials",GRID,lambda v:v["sources"]==SOURCE)
    n=r.tests("test_harmonic")
    rows=[data[i,]["row"] for i in GRID["index"]]
    groups={name:compare([v for v in rows if v["name"]==name])
            for name in sorted({v["name"] for v in rows})}
    if len(groups)!=20:
        raise ArithmeticError("missing settings")
    for v in rows:
        v.pop("res")
        v.pop("meta")
    return dict(inputs=ids,sources=SOURCE,tests=n,groups=groups,coefficients=rows)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="trials":
        i=int(args[0])
        g=fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("decay leakage")):
            result=forecast(HELD[i],g)
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=result))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
