"""Two fluorescence images of the same walk, retaining lost probability explicitly."""
from itertools import product
import sys
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from . import mixture as m, edge, protocol

IMAGE = tuple(product((.142,.149,.156),(0.,-.04,.04)))+((.10,0.),(.21,0.),(.298,0.),(.45,0.))
GRID = tuple(product(IMAGE,(0.,-.015,.015,-.03,.03),(0.,.04,.10,.24,.34)))
PANELS = m.v.t.PANELS
PHASE = np.arange(32)*np.pi/16
TESTS = ("protected_centre","return","protected_return","all")


def observe(raw,sigma,drift):
    y = {k:x@edge.detector(x.shape[1],sigma,drift) for k,x in raw.items()}
    surviving = {k:y["1D" if k in m.v.t.s.PANELS else k].sum(axis=1) for k in y}
    return y,surviving


def constraints(delta,prob):
    # For threshold 2, |E delta| <= 2 E prob iff |E delta| + 2(1-E prob) <= 2.
    # Stack both signs so the existing absolute-residual solver can be reused.
    slack = 2*(1-prob)
    return np.vstack([slack+delta,slack-delta])


def packet(i):
    (sigma,drift),bias,loss = GRID[i]
    ideal = m.response(PHASE,bias,loss,"long")
    y,w = observe(ideal,sigma,drift)
    obs = np.concatenate([m.v.t.OBS[k] for k in PANELS])
    errors = np.concatenate([m.v.BAR[k] for k in PANELS])
    keep = np.concatenate([m.v.KEEP[k] for k in PANELS])
    label = np.array(m.LABELS)
    back = np.char.startswith(label,"4B/")
    counts = np.concatenate([y[k] for k in PANELS],axis=1).T
    denom = np.concatenate([np.tile(w[k],(y[k].shape[1],1)) for k in PANELS])
    results = {}
    for mode in ("window","inclusive"):
        retained = denom if mode=="window" else np.ones_like(denom)
        for tag,mask in zip(TESTS,(keep|(label=="4B/0"),back,keep|back,np.isfinite(errors))):
            scaled = (counts[mask]-obs[mask,None]*retained[mask])/errors[mask,None]
            names = label[mask].tolist()
            if mode=="window":
                scaled = constraints(scaled,retained[mask])
                names = [s+k for s in ("+","-") for k in names]
            sol = m.minimax(scaled,names,1024)
            x = np.asarray(sol["phase_index"])*2*np.pi/sol["n"]
            raw = m.response(x,bias,loss,"long")
            trial,survival = observe(raw,sigma,drift)
            q = np.array(sol["weights"])
            accepted = {k:float(q@survival[k]) for k in trial}
            pred = np.concatenate([(q@trial[k])/(accepted[k] if mode=="window" else 1.) for k in PANELS])
            signed = (pred[mask]-obs[mask])/errors[mask]
            actual = float(abs(signed).max())
            if ((sol["classification"]=="witness" and actual>2+1.e-7) or
                (sol["classification"]=="excluded" and actual<2-1.e-7)):
                raise ArithmeticError("conditional test disagrees")
            results[mode+"/"+tag] = dict(solution=sol,actual=actual,
                missing={k:1-accepted[k] for k in ("1D","1E","1G","4B")},
                signed=(pred-obs).tolist(),before=protocol.compare(q@raw["4B"]),
                after=protocol.compare(pred[back]),lost=label[keep&(abs(pred-obs)>2*errors+1.e-13)].tolist())
    return dict(block=i,setting=GRID[i],results=results)


def reduce(packets,expected=None):
    todo = set(range(len(GRID)) if expected is None else expected)
    group = {}
    primary = None
    for params,files in packets:
        i = int(params["block"])
        x = files["imaging.json"]
        setting = x["setting"]
        if i not in todo or x["block"]!=i or (tuple(setting[0]),*setting[1:])!=GRID[i]:
            raise ValueError("unexpected detector")
        todo.remove(i)
        (sigma,drift),bias,loss = GRID[i]
        if sigma==.149 and drift==bias==loss==0.:
            primary = x
        for key,z in x["results"].items():
            region = "reported" if .142<=sigma<=.156 else "sensitivity"
            groups = [region]
            if region=="reported":
                if drift==0:
                    groups.append("undrifted")
                if bias==0. and loss==0.:
                    groups.append("balanced")
                if bias==0.:
                    groups.append("zero_bias")
            for family in groups:
                group.setdefault(family+"/"+key,[]).append((i,z))
    if todo or not group or primary is None:
        raise ValueError("missing detector blocks")
    summary = {}
    for name,pairs in group.items():
        states = [z["solution"]["classification"] for i,z in pairs]
        i,best = min(pairs,key=lambda pair:(pair[1]["solution"]["upper"],pair[0]))
        summary[name] = dict(n=len(pairs),best=i,example=best,setting=GRID[i],
            count={s:states.count(s) for s in ("witness","excluded","open")},
            lower=min(z["solution"]["lower"] for i,z in pairs))
    return dict(primary=primary,summary=summary,labels=m.LABELS)


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_imaging
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_imaging)).wasSuccessful():
            raise AssertionError("detector controls")
        i = GRID.index(((.149,0.),0.,0.))
        evidence("preview",reduce([(dict(block=i),{"imaging.json":packet(i)})],[i]))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("walk-imaging")
        evidence("imaging",dict(reduce(packets),inputs=hashes))
    else:
        evidence("imaging",packet(int(block)))
    verdict("diagnostic")
