"""Close the gaps in the dispersion envelope with identical held-data checks."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import distance_drift as old, drift_transfer as dt, drift as d, composite as m, epochs as e
from .window_audit import windows

SEAMS = (8.25,8.75,12.10,16.20)
AXIS = [(i/20,g) for i,g in product(range(148,392),(0,3,4))
        if (i/20,g) not in old.AXIS or i/20 in SEAMS]
ORDER = (*old.ORDER,"joint","learned_all","all","all_and_gain","stable_and_learned","stable_and_gain")
ANCHORS = Path(__file__).with_name("edge-controls.json")


def score(w,co,robust,legacy,j):
    use = robust & legacy
    use[-1] = False
    if not use.any():
        return [0]*len(ORDER)
    pre = old.diagnostic(w,co,robust,legacy,j)
    new = dt.compare(w,co,robust,legacy,j)
    if pre[0]!=new[0] or pre[3]!=new[1] or pre[6:]!=new[10:]:
        raise ArithmeticError("different linear comparison")
    joined = [0,0]
    if pre[5] and new[6]:
        x = np.column_stack((w[use,2:13],co[use],np.ones(use.sum())))
        y = [np.sum((x@d.influence.load()[k][0].sum(axis=0))*x,axis=1) for k in d.BASES]
        ok = np.logical_and.reduce([d.mix(y,q)<=min(d.reference(q).values()) for q in d.LEVELS[4:11]])
        if int(ok.sum())!=pre[5]:
            raise ArithmeticError("drift stability mismatch")
        keep = use.copy()
        keep[use] = ok
        shared = dt.compare(w,co,keep,legacy,j)
        joined = [shared[6],shared[9]]
    return [*pre,new[3],new[5],new[6],new[9],*joined]


def packet(law,shape,radius,solution):
    I,error = e.stellar_table(law,shape,radius)
    p = m.f.grid(solution,d.STEPS)
    counts = []
    for i,setting in enumerate(AXIS):
        counts.append([[m.test(p,name,I,setting,d.STEPS,b,diagnostic=score)
                        for b in m.BRANCHES] for name in e.e.MODELS])
        m.report(i+10,9+len(AXIS),"test gaps and boundaries across Galactic models")
    return dict(key=[law,shape,radius,solution],steps=d.STEPS,error=error,counts=counts)


def reduce(packets):
    todo = {(*abc,k) for abc in e.stars.GRID for k in e.e.ANGLES}
    shape = (len(AXIS),len(e.e.MODELS),len(m.BRANCHES),len(ORDER))
    data = {k:np.zeros(shape,dtype=np.int64) for k in e.e.ANGLES}
    for params,files in packets:
        q = files["extension.json"]
        key = tuple(params[k] for k in ("law","shape","radius","solution"))
        if key not in todo or tuple(q["key"])!=key or q["steps"]!=d.STEPS:
            raise ValueError("unexpected extension job")
        todo.remove(key)
        z = np.asarray(q["counts"],dtype=np.int64)
        if z.shape!=shape or np.any(z<0) or np.any(z>z[...,:1]) or np.any(z[...,15]>z[...,14]) or np.any(z[...,14]>z[...,5]):
            raise ValueError("extension counts")
        data[key[-1]] += z
    if todo: raise ValueError("incomplete grid")
    prior = json.loads(ANCHORS.read_bytes())
    if (prior["axis"]!=[list(p) for p in old.AXIS] or prior["laws"]!=list(e.e.MODELS)
            or prior["calibration"]!=list(m.BRANCHES) or prior["order"]!=list(old.ORDER)):
        raise ValueError("original reduction axes")
    results = {}
    checks = 0
    for solution,z in data.items():
        tab = {p:v for p,v in zip(old.AXIS,np.asarray(prior["counts"][str(solution)]))}
        for p,a in zip(AXIS,z):
            if p in tab:
                np.testing.assert_array_equal(tab[p],a[...,:10])
                checks += 1
            tab[p] = a[...,:10]
        for j,name in enumerate(e.e.MODELS):
            for k,cal in enumerate(m.BRANCHES):
                for gal in (0,3,4):
                    label = f"{name}/{solution}/{cal}/{gal}"
                    item = {}
                    for index in (0,1,3,5):
                        xs = sorted(v for (v,g),row in tab.items() if not isinstance(v,str) and g==gal and row[j,k,index])
                        if xs: item[ORDER[index]]=windows(xs)
                    for index in (11,14,15):
                        xs = [p[0] for p,row in zip(AXIS,z) if p[1]==gal and row[j,k,index]]
                        if xs: item["extension_"+ORDER[index]]=windows(xs)
                    if item: results[label]=item
    if checks!=48: raise ValueError("missing boundary controls")
    return dict(boundary_arrays=checks,order=ORDER,axis=AXIS,laws=list(e.e.MODELS),
                calibration=m.BRANCHES,ranges=results,counts={str(k):a.tolist() for k,a in data.items()})


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("action-distance-extension")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_distance_extension
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_distance_extension)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("window controls")
        if sys.argv[1]=="check":
            evidence("checks",dict(axes=AXIS,order=ORDER))
        else:
            evidence("extension",packet(sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])))
    verdict("diagnostic")
