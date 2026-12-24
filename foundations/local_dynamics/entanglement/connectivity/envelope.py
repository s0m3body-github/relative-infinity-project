"""How often does one common visibility fail a collection of pointwise bands?"""
import math
import numpy as np
from ..batch import main
from .source import graph
from .link import chain


def width(values,sigma):
    # A family of real intervals intersects iff every pair intersects.
    # Include the exact [0,1] physical interval and all pairs of observations.
    need = np.maximum(0,np.maximum((values-1)/sigma,-values/sigma).max(axis=1))
    for j in range(len(sigma)):
        for k in range(j):
            need = np.maximum(need,abs(values[:,j]-values[:,k])/(sigma[j]+sigma[k]))
    return need


def run(group,grid,rho,reps=65536):
    data = graph()[group]
    n = np.array(sorted(data))
    y,s = np.array([data[i] for i in n]).T
    h = np.array([j-chain(int(j),group!="minus",int(grid),2) for j in n])
    if (h<=0).any():
        raise ValueError("Degenerate visibility lever")
    values,err = (n-y)/h, s/h
    required = float(width(values[None,:],err)[0])
    lower,upper = values-2*err,values+2*err
    cov = np.outer(err,err)*(float(rho)**abs(n[:,None]-n[None,:]))
    # This is a retrospective null diagnostic, separate from the N=2 forecast.
    weights = np.linalg.solve(cov,np.ones(len(err)))
    fitted = float(np.clip(values@weights/weights.sum(),0.,1.))
    seed = [20261220,103,["plus","minus","mixed"].index(group),int(float(rho)*100)]
    # Matched noise across grids.
    standard = np.random.default_rng(seed).standard_normal((reps,len(err)))
    null = fitted + standard @ np.linalg.cholesky(cov).T
    simulated = width(null,err)
    def rate(mask):
        p = (1+int(mask.sum()))/(1+reps)
        return [p,math.sqrt(p*(1-p)/reps)]
    return dict(seed=seed,trials=reps,required_width=required,
                cuts=[int(n[lower.argmax()]),int(n[upper.argmin()])],
                intersection=[float(max(0,lower.max())),float(min(1,upper.min()))],
                visibility=fitted,minimum_extra_visibility_span=float(max(0,lower.max()-upper.min())),
                tail=rate(simulated>=required),rate_no_common_at_two=rate(simulated>2),
                critical95=float(np.quantile(simulated,.95)))


def reduce(data):
    for (group,g,rho),v in data.items():
        valid = v["intersection"][0]<=v["intersection"][1]
        if valid!=(v["required_width"]<=2):
            raise ValueError("Intersection disagrees with minimax check")
    return dict(tests={"/".join(k):v for k,v in sorted(data.items())})


if __name__=="__main__":
    main(run,reduce)
