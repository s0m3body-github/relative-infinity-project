"""One early S2 refit per fixed law. Assess every model with the same archived GR errors."""
import gzip
import json
from pathlib import Path

import numpy as np
from ..s2_redshift import dynamics, fit
from .optics import field, summary


DATA = Path(dynamics.__file__).with_name("data")


def prediction(clock, ruler, case, tighter=False):
    a = fit.Calibration(correlation=0. if case=="primary" else .55, keep_confused=case=="flagged")
    rule = lambda u: field(clock,ruler,u)
    kw = dict(rtol=4e-13,precision="tight") if tighter else {}
    p, coeff, held, _, cost = dynamics.solve(a,rule,**kw)
    direct = np.r_[a.x[~a.a],a.y[~a.a],a.v[~a.b]]
    ref = json.loads((DATA/f"gr-{case}.json").read_text())
    np.testing.assert_allclose(direct,ref["observed"],rtol=0,atol=1e-10)
    if a.a.sum()!=40 or a.b.sum()!=96 or len(held)!=(31 if case=="flagged" else 29):
        raise ValueError("unexpected data split")
    with gzip.open(DATA/f"gr-{case}.jsonl.gz","rt") as stream:
        blocks = sorted(map(json.loads,stream),key=lambda b:b["block"])
    for k,b in enumerate(blocks,4096):
        if (b["block"],b["law"],b["case"]) != (k,"gr",case):
            raise ValueError("inconsistent benchmark")
    train, test = np.split(np.concatenate([b["errors"] for b in blocks]),2)
    root = np.linalg.cholesky(np.cov(train.T))
    def distance(v):
        return np.linalg.norm(np.linalg.solve(root,v.T),axis=0)
    scores = distance(test)
    def tail(x):
        return (int((scores>=distance(x)).sum())+1)/(len(scores)+1)
    if abs(tail(np.array(ref["signed"])) - ref["precision"]["joint"]["frozen"]["tail"])>1e-10:
        raise ValueError("benchmark drift")
    signed = held-direct
    difference = held-np.array(ref["prediction"])
    return dict(orbit=p.tolist(),instrument=coeff.tolist(),training_cost=float(cost),
                residual=signed.tolist(),gr_scale_uas=float(dynamics.angular(p)),
                tail_on_gr_errors=tail(signed),separation=float(distance(difference)),
                sky_rms_mas=float(np.mean(signed[:-19]**2)**.5),
                velocity_rms_kms=float(np.mean(signed[-19:]**2)**.5))


def run(clock, ruler):
    panels = {k:prediction(clock,ruler,k) for k in ("primary","correlated","flagged")}
    refined = prediction(clock,ruler,"primary",True)
    p = panels["primary"]
    change = np.array(p["residual"])-refined["residual"]
    out = summary(clock,ruler)
    out.update(s2=panels,refined=refined,diameter_uas=2*out["impact"]*p["gr_scale_uas"],
               max_change_mas=float(max(abs(change[:-19]))),
               max_change_kms=float(max(abs(change[-19:]))))
    if not np.isfinite(change).all() or out["max_change_mas"]>.005 or out["max_change_kms"]>.1:
        raise ArithmeticError("primary orbit needs further resolution")
    return out


if __name__=="__main__":
    import sys
    print(json.dumps(run(*sys.argv[1:]),allow_nan=False))
