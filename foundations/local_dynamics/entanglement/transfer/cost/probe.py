"""An explicitly hypothetical local receiver with two ordered clock probes."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha

SOURCE = Path(__file__).parent.parent/"frame-check.json"
MODES = ("balanced","use","return","hidden")
SIGNS = (-1,1)


def parameters(axis):
    data = json.loads(SOURCE.read_text())["rows"]["optical"]["apparatus"]["pooled"]
    return 2*data[axis]["predicted"]-1


def bias(mode,h,order):
    if mode=="balanced":
        return 0.,0.
    if mode=="use":
        return h,h
    if mode=="return":
        return h,-h
    if mode=="hidden":
        first = order*(1+h)/2
        return first,-first
    raise KeyError(mode)


def summaries(delta):
    # delta = P(local records | new bit +) - P(local records | new bit -).
    total = {(r,t):0. for r,t in product(SIGNS,(-2,0,2))}
    out = {k:0. for k in ("spin","early","late","first_pair","second_pair","triple")}
    for (r,a,b),mass in delta.items():
        total[r,a+b] += mass
        for key,value in zip(out,(r,a,b,r*a,r*b,r*a*b)):
            if value==1:
                out[key] += mass
    return dict(**out,tv=sum(map(abs,delta.values()))/2,total_tv=sum(map(abs,total.values()))/2)


def exact(mode,v,p,alpha):
    if abs(alpha)>min(p,1-p) or abs(v)>1:
        raise ValueError("invalid probability")
    mass = {}
    for x in SIGNS:
        dist = {}
        for r,a,b in product(SIGNS,repeat=3):
            weight = 0.
            for h,order in product(SIGNS,repeat=2):
                k,l = bias(mode,h,order)
                weight += ((1+x*h*r*v)/2)*(.5+a*(p+alpha*k-.5))*(.5+b*(p+alpha*l-.5))/4
            dist[r,a,b] = weight
        if abs(sum(dist.values())-1)>1.e-12 or min(dist.values()) < -1.e-12:
            raise ArithmeticError("probability mass")
        mass[x] = dist
    return summaries({key:mass[1][key]-mass[-1][key] for key in mass[1]})


def run(axis,alpha,p,seed,n=2**20):
    v = parameters(axis)
    rng = np.random.default_rng(921749+seed)
    x,h,order = rng.choice(SIGNS,(3,n)).astype(np.int8)
    r = x*h*np.where(rng.random(n)<(1+v)/2,1,-1)
    first,second = rng.random((2,n))
    outcomes = {}
    for mode in MODES:
        k,l = bias(mode,h,order)
        a,b = (first<p+alpha*k),(second<p+alpha*l)
        codes = 4*(r>0)+2*a+b
        hist = np.bincount(codes+8*(x>0),minlength=16).reshape(2,8)
        m = hist / hist.sum(axis=1,keepdims=True)
        sampled = summaries(dict(zip(product(SIGNS,repeat=3),m[1]-m[0])))
        outcomes[mode] = dict(target=exact(mode,v,p,alpha),sample=sampled,hist=hist.tolist())
    return dict(input=sha(SOURCE),count=n,visibility=v,outcomes=outcomes)
