"""Permutation checks within each actual trial sequence, conditional on its values."""
from itertools import product
from math import comb
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import trials as t

HERE = Path(__file__).parent
FILES = ("protocol.md","order.py","test_order.py")
SOURCES = t.SOURCES|{name:sha(HERE/name) for name in FILES}|{"trials_results.json":sha(t.HERE/"trials_results.json")}
OLD = json.loads((t.HERE/"trials_results.json").read_bytes())
assert OLD["sources"]==t.SOURCES and not OLD["flags"]
ORDERS = ("2","30","60","90")
READINGS = ("p","alternate")
NAMES = ("steps","drift","mean_block","spread_block")
BATCHES,SIZE = 16,8192
KEYS = list(product(ORDERS,("grey","red")))
TESTS = ("tests","timing","phase","clocks")
GRID = dict(part=[*TESTS,*(f"{n}_{colour}_{i}" for n,colour in KEYS for i in range(BATCHES))])


def runs_tail(m,r):
    h = m//2
    distance = abs(r-h-1)
    count = 0
    for j in range(1,h+1):
        a,b = comb(h-1,j-1),comb(h-1,j)
        if abs(2*j-h-1)>=distance:
            count += 2*a*a
        if abs(2*j-h)>=distance:
            count += 2*a*b
    return count/comb(m,h)


def window(y):
    m = y.shape[-1]
    sigma = np.sqrt((y*y).sum(axis=-1)/(m*(m-1)))
    prefix = np.pad(y.cumsum(axis=1),((0,0),(1,0)))
    best = np.full(len(y),-1.)
    start,end = np.zeros(len(y),int),np.zeros(len(y),int)
    for k in range(3,m//2+1):
        score = abs(prefix[:,k:]-prefix[:,:-k])
        idx = score.argmax(axis=1)
        value = score[np.arange(len(y)),idx]/(np.sqrt(k*(m-k))*sigma)
        take = value>best
        start[take],end[take],best[take] = idx[take],idx[take]+k-1,value[take]
    return best,start,end


def values(x):
    y = x-x.mean(axis=1,keepdims=True)
    total = (y*y).sum(axis=1)
    index = np.arange(x.shape[1])-(x.shape[1]-1)/2.
    steps = (np.diff(y,axis=1)**2).sum(axis=1)/total
    drift = (y*index).sum(axis=1)/np.sqrt(total*sum(index**2))
    loc = window(y)
    scale = window(y*y-(y*y).mean(axis=1,keepdims=True))
    return steps,drift,loc,scale


def metrics(x):
    s,d,u,v = values(x)
    return np.column_stack((abs(s-2),abs(d),u[0],v[0]))


def description(x):
    s,d,u,v = values(x[None,:])
    rank = x>np.median(x)
    assert sum(rank)==len(x)//2
    runs = 1+int(np.count_nonzero(np.diff(rank)))
    def coords(q):
        return [int(q[i][0]) for i in (1,2)]
    return dict(steps=float(s[0]),drift=float(d[0]),
                slope=float(d[0]*np.std(x)/np.std(np.arange(len(x)))),
                mean_window=coords(u),spread_window=coords(v),
                mean_block=float(u[0][0]),spread_block=float(v[0][0]),
                runs=runs,runs_p=runs_tail(len(x),runs))


def trace(n,colour):
    return OLD["shots"][n][int(colour=="red")]


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_order")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    if k in TESTS:
        return t.run(k)
    n,c,i = k.split("_")
    z = trace(n,c)
    rng = np.random.default_rng([2197303,int(n),int(c=="red"),int(i)])
    perms = rng.random((SIZE,len(z["p"]))).argsort(axis=1)
    result = {}
    for key in READINGS:
        x = np.array(z[key])
        target = metrics(x[None,:])[0]
        scores = metrics(x[perms])
        result[key] = dict(target=target.tolist(),counts=(scores>=target-1.e-10).sum(axis=0).tolist())
    return result


def compare():
    data,digests = collect("world-trial-order-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = {k:data[k,]["row"] for k in TESTS}
    flags = [k for k,q in tests.items() if not q["ok"]]
    result = {}
    for key in READINGS:
        rows,allp = {},[]
        for n,c in KEYS:
            name = n+"_"+c
            a = trace(n,c)
            x = np.array(a[key])
            desc = description(x)
            first = a["trial"][0]
            for label in ("mean_window","spread_window"):
                desc[label] = [j+first for j in desc[label]]
            groups = [data[f"{name}_{j}",]["row"][key] for j in range(BATCHES)]
            assert all(np.allclose(q["target"],metrics(x[None,:])[0],atol=1.e-10,rtol=0.) for q in groups)
            counts = np.array([q["counts"] for q in groups])
            def tails(a):
                p = (1+a.sum(axis=0))/(1+SIZE*len(a))
                return dict(zip(NAMES,p.tolist()))|dict(runs=desc["runs_p"])
            raw = tails(counts)
            rows[name] = dict(values=desc,raw=raw,first=tails(counts[:BATCHES//2]),
                              last=tails(counts[BATCHES//2:]),holm={})
            allp.extend((p,name,label) for label,p in raw.items())
        prev = 0.
        for j,(p,name,label) in enumerate(sorted(allp)):
            prev = max(prev,min(1.,p*(len(allp)-j)))
            rows[name]["holm"][label] = prev
        result[key] = dict(rows=rows,smallest=sorted(allp)[:6])
    return dict(inputs=digests,sources=SOURCES,tests=tests,flags=flags,draws=SIZE*BATCHES,results=result)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
