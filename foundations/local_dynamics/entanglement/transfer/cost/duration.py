"""Bradley et al. 4TU 16887658.v3. Transfer X/Y decay between pulse durations."""
from pathlib import Path
import json
import numpy as np
from rip_queue.data import sha
from ..records import residual

DATA = Path(__file__).with_name("data")
CUTS = ("0","1","5")
SCALINGS = ("attempt","elapsed","phase","microwave")


def inputs():
    return {f.name:sha(f) for f in sorted(DATA.glob("*.json"))}


def read(fast):
    raw = json.loads((DATA/("data_s5.json" if fast else "data_2c.json")).read_text())
    out = []
    for j in range(3):
        start = 3*j if fast else 0
        middle = start+1 if fast else 1+2*j
        tail = 9+2*j if fast else 7+2*j
        rows = np.array([raw[start],raw[middle],raw[middle+1],raw[tail],raw[tail+1]])
        rows = rows[:,np.argsort(rows[0])]
        if j and not np.array_equal(rows[0],out[0][0]):
            raise ValueError("unmatched charge cuts")
        if j and np.any(rows[3] < out[-1][3]):
            raise ValueError("selection must be nested")
        out.append(rows)
    return out


def weight(rule):
    return dict(attempt=1.,elapsed=6.3/9.,phase=(6.3/9.)**2,microwave=.1/2.8)[rule]


def published():
    # Replay of Table 2 fits at Fig. 2c points, never an independent prediction.
    rows = {}
    for cut,(n,y,u,rejected,_),N,p in zip(CUTS,read(False),(133000,180000,207000),(1.,1.09,1.09)):
        fit = .49*np.exp(-(n/N)**p)
        rows[cut] = dict(count=n.tolist(),rejected=rejected.tolist(),
                         readings=[residual(a,(b,c)) for a,b,c in zip(fit,y,u)])
    return rows


def compare(power,anchors,source,seed,draws=4096):
    fast = read(True)
    n,y,u,r5,e5 = fast[-1]
    # The main (equatorial) scale and the adverse pooled scale overlap Fig. 2c.
    scale,err = (190000,8000) if source=="xy" else (207000,8000)
    rng = np.random.default_rng(692407+seed)
    N = np.r_[scale,np.clip(rng.normal(scale,err,draws),1,None)][:,None]
    obs = np.vstack([y,rng.normal(y,u,(draws,len(n)))])
    cuts = {}
    for cut,(_,_,_,reject,width) in zip(CUTS,fast):
        cuts[cut] = np.vstack([reject,np.clip(rng.normal(reject,width,(draws,len(n))),0,.999999)])
    results = {}
    for model in SCALINGS:
        unit = np.exp(-(n*weight(model)/N)**power)
        q = unit[:,:anchors]/u[:anchors]
        amplitude = np.clip(np.sum(q*obs[:,:anchors]/u[:anchors],axis=1)/
                            np.sum(q*q,axis=1),0,1)
        strict = amplitude[:,None]*unit
        variants = {}
        for cut,(_,target,width,rejection,_) in zip(CUTS,fast):
            # Two limiting selection responses, with no free threshold-dependent gain.
            for selection in (("unchanged",) if cut=="5" else ("unchanged","erased")):
                pred = strict
                if selection=="erased":
                    pred = pred*np.minimum(1.,(1-cuts["5"])/(1-cuts[cut]))
                hold = np.arange(len(n))>=anchors
                z = (pred[0]-target)/width
                low,high = np.quantile(pred[1:],[.025,.975],axis=0)
                bad = ((low>target+2*width)|(high<target-2*width))&hold
                variants[cut+"/"+selection] = dict(
                    mean_abs=float(np.mean(abs(z[hold]))),
                    signed=float(np.mean(z[hold])),
                    out=n[bad].tolist(), rejected=rejection.tolist(), bands=[low.tolist(),high.tolist()],
                    readings=[residual(a,(b,c)) for a,b,c in zip(pred[0],target,width)])
        results[model] = dict(curves=variants,amplitude=amplitude[0],
                              predicted_scale=scale/weight(model),
                              printed_scale=residual(scale/weight(model),(419000,96000)))
    return dict(counts=n.tolist(), calibration=n[:anchors].tolist(), source=source,
                draws=draws,results=results)
