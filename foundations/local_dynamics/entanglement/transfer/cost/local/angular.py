"""One pair of directional distributions across all timings, fitted at 15 ns only."""
import numpy as np
from ... import receiver
from .. import device
from . import link

PRIMARY = "diffusion/count/redistribute/accepted/detector"


def prepared(k,w,shape,acceptance,split):
    v = 1. if shape=="perfect" else link.visibilities(k,shape)[w]
    p = link.target(k,w,True)[2]/link.target(k,15.,True)[2] if acceptance=="count" else 1.
    rho = link.optical(k,w,True,p,v)
    if split=="paired":
        q = link.factor(rho,link.target(k,w,True)[0])
    else:
        cal = link.optical(k,15.,True,1.,1. if shape=="perfect" else .90)
        q = link.factor(cal,link.target(k,15.,True)[0])**{"detector":0.,"shared":.5,"prepared":1.}[split]
    if not 0<=q<=1:
        return None,False
    return link.phase(rho,q),True


def experiment(shape,acceptance,memory,bar,split,survival=None):
    rows = {}
    s = link.history(memory) if survival is None else survival
    gates = receiver.gates()
    for w,tag in link.GATES.items():
        states = [prepared(k,w,shape,acceptance,split) for k in link.LINKS]
        if not all(ok for _,ok in states):
            return {}
        pairs = tuple(r for r,_ in states)
        cells = device.source_corners(pairs,"average",bar,s)[0]
        obs = device.readings() if w==15. else {}
        obs["pooled"] = gates[tag]
        obs["unconditional"] = gates[tag+" (unconditional)"]
        rows[w] = (cells,obs)
    return rows


def residuals(cells,obs,weights):
    raw = (weights@cells.reshape(9,-1)).reshape(-1,6,5,2)
    result = device.observables(raw)
    values = np.column_stack([result[group] for group in obs])
    y,u = np.array([s for group in obs.values() for s in group.values()]).T
    return (values-y)/u


def readout(data,weights):
    return np.column_stack([residuals(c,o,weights) for c,o in data.values()])


def labels(data):
    return [f"{w:g}/{group}/{name}" for w,(_,obs) in data.items()
            for group,v in obs.items() for name in v]


def search(data,n,same):
    mix = device.mix(n)
    size = len(mix)
    total = size if same else size*size
    fit = np.inf
    good = passed = 0
    example = None
    for start in range(0,total,8192):
        i = np.arange(start,min(start+8192,total))
        left,right = (mix[i],mix[i]) if same else (mix[i//size],mix[i%size])
        weights = (left[:,:,None]*right[:,None,:]).reshape(-1,9)
        train = np.max(abs(residuals(*data[15.],weights)),axis=1)
        ix = np.argmin(train)
        if train[ix]<fit:
            fit = train[ix]
            directions = [left[ix].tolist(),right[ix].tolist()]
            chosen = weights[ix:ix+1].copy()
        idx = np.flatnonzero(train<=2.)
        good += len(idx)
        for w,(cells,obs) in data.items():
            if w==15. or not len(idx):
                continue
            idx = idx[np.max(abs(residuals(cells,obs,weights[idx])),axis=1)<=2.]
        passed += len(idx)
        if len(idx) and example is None:
            j = idx[0]
            example = dict(directions=[left[j],right[j]],
                           widths=dict(zip(labels(data),readout(data,weights[j:j+1])[0],strict=True)))
    scores = readout(data,chosen)[0]
    return dict(tested=total,training=good,all_windows=passed,example=example,
                fit=fit,directions=directions,reserved=np.max(abs(scores[18:])),
                widths=dict(zip(labels(data),scores,strict=True)))


def run(shape,acceptance,memory,bar,split):
    data = experiment(shape,acceptance,memory,bar,split)
    if not data:
        return dict(unavailable=True)
    return {**{str(n):search(data,n,False) for n in (12,24,48)},"same":search(data,120,True)}


def reduce(rows):
    results = {}
    for key,v in rows.items():
        if "unavailable" in v:
            results[key] = v
            continue
        if not v["48"]["fit"]<=v["24"]["fit"]+1.e-10<=v["12"]["fit"]+2.e-10:
            raise ValueError("non-nested refinement")
        results[key] = {level:{k:item[k] for k in ("tested","training","all_windows","fit",
                        "reserved","directions","example")} for level,item in v.items()}
    return dict(primary=rows[PRIMARY],cases=results)
