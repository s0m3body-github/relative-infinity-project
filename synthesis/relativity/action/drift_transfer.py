"""Fit receiver drift on training visits and score the same orbit in held observations."""
from functools import lru_cache
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import drift, distance_drift as distance, composite as m, epochs as e, influence

FOLDS = ("visit", "band", "epoch")
MODES = ("linear", "slope", "joint", "scaled")
VARIANCES = (0., .0625, .25, 1., 4., 16., 64., 256., 1024., 4096., 16384.)
ORDER = ("eligible", "linear", "slope", "joint", "scaled", "learned_all", "all",
         "fixed_joint", "motion_gain", "all_and_gain", "screen", "visit", "band", "epoch")
CONTROLS = Path(__file__).with_name("drift-controls.json")
STEPS = drift.STEPS


def mix(blocks, v, w):
    # Constant-removed Gram minus two orthogonal rank-one projections.
    a,b,c = blocks
    return a - (v/(1+v))*(a-b) - (w/(1+w))*(b-c)


def objective(g, v, w, n, df, scaled):
    rss, vol = drift.fit(g)
    scale = rss/df if scaled else 1.
    if not scale > 0: raise ValueError("unidentifiable variance")
    score = rss/scale + df*np.log(scale) + vol + n*(np.log1p(v) + np.log1p(w))
    return float(score), float(scale)


def choose(train, n, rows):
    # The free orbit uses only training visits. Each visit loses one offset.
    df = rows - n - 11
    if df <= 0: raise ValueError("insufficient training data")
    candidates = {}
    for v in VARIANCES:
        for w in VARIANCES:
            g = mix(train,v,w)
            for scaled in (False,True):
                value, scale = objective(g,v,w,n,df,scaled)
                key = "scaled" if scaled else "joint"
                row = (value,v,w,scale)
                candidates[key] = min(row,candidates.get(key,row))
                if not scaled and w==0:
                    candidates["slope"] = min(row,candidates.get("slope",row))
    return {k:x[1:] for k,x in candidates.items()}


def small(a):
    indices = [*range(11),a.shape[-1]-1]
    return a[...,indices,:][...,indices]


@lru_cache(None)
def design():
    data = influence.load()
    blocks = np.array([data[k][0] for k in drift.BASES])
    meta = data["linear"][1]
    for k in drift.BASES:
        if [(r["mjd"],r["n"],r["band"]) for r in data[k][1]] != [
                (r["mjd"],r["n"],r["band"]) for r in meta]:
            raise ValueError("visit ordering")
    n = np.asarray([r["n"] for r in meta])
    if len(n)!=30 or n.sum()!=5581 or n.min()<3: raise ValueError("visit counts")
    labels = (np.arange(len(n)),np.array([r["band"] for r in meta]),
              np.array([int((r["mjd"]-57405)//365.25) for r in meta]))
    design = np.zeros((len(MODES),len(FOLDS),*blocks.shape[-2:]))
    threshold = np.zeros(design.shape[:2])
    records = {k:[] for k in FOLDS}
    for i, groups in enumerate(labels):
        for label in np.unique(groups):
            test = groups==label
            train = small(blocks[:,~test].sum(axis=1))
            held = blocks[:,test].sum(axis=1)
            pars = choose(train,int(sum(~test)),int(n[~test].sum()))
            row = {"group":str(label),"training_visits":int(sum(~test)),
                   "held":np.flatnonzero(test).tolist(),"settings":pars}
            for j,mode in enumerate(MODES):
                if mode=="linear":
                    a,b,scale = train[1],held[1],1.
                else:
                    v,w,scale = pars[mode]
                    a,b = mix(train,v,w),mix(held,v,w)
                # Compare within each fold using one covariance on both sides.
                # Terms from the common measurement noise determinant cancel.
                base, prior = drift.fit(a)
                total, post = drift.fit(a+small(b))
                limit = (total-base)/scale + post-prior
                threshold[j,i] += limit
                design[j,i] += b/scale
                row[mode] = limit
            records[FOLDS[i]].append(row)
    return design, threshold, records


def compare(w, co, robust, legacy, j, worked=False):
    eligible = robust & legacy
    eligible[-1] = False  # duplicate central row
    idx = np.flatnonzero(eligible)
    if worked: idx = np.r_[idx,j]
    if not len(idx): return [0]*len(ORDER)
    x = np.column_stack((w[idx,2:13],co[idx],np.ones(len(idx))))
    mat, limit, _ = design()
    def losses(a, g):
        return np.stack([np.sum((a@r)*a,axis=1) for r in g.reshape((-1,*g.shape[-2:]))],axis=1
                        ).reshape(len(a),*g.shape[:2])-limit
    delta = losses(x,mat)
    # Freeze all four varying terms at their reference values. All 11 controls stay fixed.
    static = losses(np.column_stack((x[:,:11],x[:,-1])),small(mat))
    screen = delta[:,0,0] + limit[0,0] - drift.reference(1.)["screen"]
    if worked:
        return dict(eligible=bool(eligible[j]),moving=delta[-1].tolist(),
                    frozen=static[-1].tolist(),screen=float(screen[-1]))
    wins = (delta<=0).all(axis=2)
    original = wins[:,0] & (screen<=0)
    learned = wins[:,1:].all(axis=1)
    gain = (delta[:,2] < static[:,2]).all(axis=1)
    cuts = [original, *wins[:,1:].T, learned, learned & original,
            (static[:,2]<=0).all(axis=1), gain, learned & original & gain, screen<=0,
            *(delta[:,0]<=0).T]
    return [len(idx), *(int(t.sum()) for t in cuts)]


def packet(law,shape,radius,solution):
    inertia,err = e.stellar_table(law,shape,radius)
    p = m.f.grid(solution,STEPS)
    counts,anchors = [],{}
    for i,setting in enumerate(distance.AXIS):
        counts.append([[m.test(p,name,inertia,setting,STEPS,branch,diagnostic=compare)
                        for branch in m.BRANCHES] for name in e.e.MODELS])
        if (law,shape,radius)==("stress","smooth",120) and setting in ((8.5,0),(13.85,0)):
            for name in e.e.MODELS:
                def example(*args):
                    return compare(*args,worked=True)
                anchors[f"{name}/{solution}/{setting[0]}"] = m.test(
                    p,name,inertia,setting,STEPS,"retained",diagnostic=example)
        m.report(i+10,9+len(distance.AXIS),"transfer receiver drift to withheld data")
    return dict(key=[law,shape,radius,solution],steps=STEPS,error=err,counts=counts,worked=anchors)


def check_controls(data):
    previous = json.loads(CONTROLS.read_bytes())
    if previous["levels"][7]!=1.: raise ValueError("original level")
    checked = 0
    for k,z in data.items():
        for i,name in enumerate(e.e.MODELS):
            for d in m.tied.DISTANCES:
                a = distance.AXIS.index((d,0))
                for j,b in enumerate(m.BRANCHES):
                    old = previous["models"][f"{name}/{k}"][str(d)][b]
                    np.testing.assert_array_equal(z[a,i,j,[0,1,10,11,12,13]],
                             [old["eligible"],old["common"][7],*old["counts"][7]])
                    checked += 1
    return checked


def reduce(packets):
    todo = {(*abc,k) for abc in e.stars.GRID for k in e.e.ANGLES}
    shape = (len(distance.AXIS),len(e.e.MODELS),len(m.BRANCHES),len(ORDER))
    data = {k:np.zeros(shape,dtype=np.int64) for k in e.e.ANGLES}
    structures = {k:np.zeros(shape[:-1]+(3,),dtype=np.int64) for k in data}
    worked = {}
    for params,files in packets:
        q = files["transfer.json"]
        key = tuple(params[k] for k in ("law","shape","radius","solution"))
        if key not in todo or tuple(q["key"])!=key or q["steps"]!=STEPS:
            raise ValueError("wrong physical grid")
        todo.remove(key)
        z = np.asarray(q["counts"],dtype=np.int64)
        if z.shape!=shape or np.any(z<0) or np.any(z>z[...,:1]) or np.any(z[...,9]>z[...,6]):
            raise ValueError("inconsistent prediction counts")
        data[key[-1]] += z
        structures[key[-1]] += z[...,[5,6,9]]>0
        worked.update(q["worked"])
    if todo or len(worked)!=40: raise ValueError("missing grid cells")
    checked = check_controls(data)
    mat,threshold,records = design()
    return dict(order=ORDER,modes=MODES,folds=FOLDS,axis=distance.AXIS,laws=list(e.e.MODELS),
                calibration=m.BRANCHES,steps=STEPS,checked=checked,worked=worked,
                fits=records,threshold=threshold.tolist(),counts={str(k):a.tolist() for k,a in data.items()},
                stellar_all={str(k):a.tolist() for k,a in structures.items()})


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("action-drift-transfer")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_drift_transfer
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_drift_transfer)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("forecast control")
        if sys.argv[1]=="check":
            evidence("checks",dict(fits=design()[2],threshold=design()[1].tolist()))
        else:
            evidence("transfer",packet(sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])))
    verdict("diagnostic")
