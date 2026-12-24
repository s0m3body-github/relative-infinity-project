"""Conditional instrument sensitivity, no adjustment to any fitted trajectory."""
from math import erf, exp, sqrt, pi
import numpy as np
from scipy.optimize import brentq
from scipy.stats import ncx2
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict
from .. import memory,records

ID = "3494ff8d66c94482aa110f9fe5b34ccd"


def moments(m,s):
    x = m/s
    mu = (s*sqrt(8/pi) if x<1.e-7 else
          s*sqrt(2/pi)*exp(-x*x/2)+(m+s*s/m)*erf(x/sqrt(2)))
    return mu,sqrt(max(0.,m*m+3*s*s-mu*mu))


def sigma(m,width):
    return brentq(lambda s:moments(m,s)[1]-width,.9*width,1.6*width)


def inspect(law,group,pred):
    pulse,g = group.split("/")
    n,obs,err = memory.series("wL",pulse,g)
    rows = []
    for i,k in enumerate(n):
        if k not in pred["held"]:
            continue
        m = pred["readings"][i]["predicted"]
        unshifted = records.residual(m,(obs[:,i].mean(),err[:,i].mean()))
        entry = dict(n=int(k),original=unshifted)
        for name in ("component","length"):
            parts = []
            for v,w in zip(obs[:,i],err[:,i]):
                s = w if name=="component" else sigma(m,w)
                mu,u = moments(m,s)
                tail = ncx2.sf((v/s)**2,3,(m/s)**2)
                parts.append(dict(observed=v,sigma=s,predicted=mu,width=u,upper=tail))
            mu = np.mean([r["predicted"] for r in parts])
            u = np.mean([r["width"] for r in parts])
            entry[name] = dict(pooled=records.residual(mu,(obs[:,i].mean(),u)),details=parts)
        rows.append(entry)
    return rows


def review():
    spec = dict(recipe="cost-retention",revision="c37defaa5de075bd1d161e9ef0ee76831df5c0d9",
                parameters=dict(axis="XY",drift="0",pulse="wP",shared="1",split="short",steps="241"))
    data,hashes = load({ID:spec})
    parent = data[ID]["cost.json"]
    if parent["archive"]["hermans"]!=records.inputs():
        raise ValueError("archive mismatch")
    out = {}
    for law,fit in parent["result"]["laws"].items():
        out[law] = {key:inspect(law,key,p) for key,p in fit["groups"].items()}
    return dict(inputs=hashes,results=out)


if __name__=="__main__":
    evidence("length",review())
    verdict("diagnostic")
