"""One extra reading at fixed time, and paired return delays from identical matter."""
import json
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .scheduled import AREA


def score(y, pred):
    err = np.asarray(pred)-np.asarray(y)
    return dict(mae=float(np.mean(abs(err))), maximum=float(max(abs(err))),
                residuals=err.tolist())


def heldout(data, mesh):
    # Measured 64-unit differences are available before every maximum.
    keys = list(range(300,501,10))
    sample = []
    for k in keys:
        d = data[f"AB_light_192_{k}_{mesh}"]
        left,right = np.array(d["history"][1:3])
        if d["invalid"] or (left[0],right[0])!=(64.,128.) or d["charge"]["turn"][0]<=128:
            raise ValueError((mesh,k))
        change = (right-left)/64
        sample.append([right[1], change[1], change[2], np.mean(change[3:5]),
                       right[1]**2, d["charge"]["turn"][0]-128])
    arr = np.array(sample)
    y = arr[:,-1]
    result = {}
    for name,cols in (("matter",[0,1]),("mean",[0,1,2]),("local",[0,1,3]),
                      ("gap_squared",[0,1,4])):
        x = arr[:,cols]
        train = x[::2]
        mat = np.column_stack((np.ones(len(x)),(x-train.mean(axis=0))/train.std(axis=0)))
        coeff,_,rank,s = np.linalg.lstsq(mat[::2],y[::2],rcond=None)
        result[name] = dict(**score(y[1::2],mat[1::2]@coeff),rank=int(rank),
                            condition=float(s[0]/s[-1]),coefficients=coeff.tolist())
    return dict(samples=sample,train=keys[::2],test=keys[1::2],predictions=result)


def paired(data, mesh):
    # Compare differences only. Within a matched launch all matter inputs agree.
    fit, test = [], []
    for k in [100,200,300,500,*range(310,500,20)]:
        row = data[f"AB_light_192_{k}_{mesh}"]["branches"]
        a = row["A"]
        for tag in ("D","C","mean","fluct"):
            b = row[tag]
            if b["current"]!=a["current"] or b["arrival"] is None:
                raise ValueError((mesh,k,tag))
            (test if k%20 else fit).append([k,tag,b["start"]["bt"]-a["start"]["bt"],
                                             b["arrival"]-a["arrival"]])
    x,y = np.array([s[2:] for s in fit]).T
    slope = float((x@y)/(x@x))
    x,y = np.array([s[2:] for s in test]).T
    return dict(fit=fit,test=test,slope=slope,matter=score(y,0.),mean=score(y,slope*x),
                per_tag={tag:score(y[i::4],slope*x[i::4]) for i,tag in
                         enumerate(("D","C","mean","fluct"))})


if __name__=="__main__":
    files = ("turn_pairs_results.json","turn_reverse_results.json","turn_interventions.json","turn_memory.py")
    pairs,turns = [json.loads((AREA/name).read_text()) for name in files[:2]]
    evidence("summary",dict(sources={k:sha(AREA/k) for k in files},flags=turns["flags"],
        protocol="Exploratory models on frozen holdouts. Time to peak at 128 and paired differences of return times are different targets. Positive residuals are late.",
        timing={str(n):heldout(pairs["rows"],n) for n in (8,16,32)},
        delays={str(n):paired(turns["rows"],n) for n in (8,16,32)}))
    verdict("diagnostic")
