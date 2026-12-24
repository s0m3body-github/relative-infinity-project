"""Bare response to the first four terms of a common screened source."""
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, log_dressing as d
from .record_audit import sigma, response

OLD = scheduled.AREA/"log_dressing_results.json"


def kernel(angles,detector,n):
    j = d.p.Grid(128,n)
    x = j.x
    rho = sum(sigma(x,a,1.) for a in angles)
    W = response(x,detector,1.)/np.cos(detector)
    r = x[:,None]-x
    t = x[:,None]+x
    out = []
    for p,c in ((1,.5),(2,-.25),(3,1/12),(4,-1/48)):
        op = j.I*r**p+(j.W-j.I)*(-r)**p+j.W*(t**p-2*x**p)
        out.append(float(c*2*(j.W*W)@(op@rho)))
    return np.array(out)


def difference(angles,n):
    return kernel(angles,angles[-1],n)-kernel(angles,angles[0],n)


def slope(angles,s,b,n):
    j,y,h,J,S,err = d.profile(angles,s,0.,b,n)
    # Subtract the spatially constant drive before solving for the matter response.
    z = j.G@S
    force = J[:len(y),len(y):]@(z[0]-z)
    dw = d.linear(J[:len(y),:len(y)],force)[-2:]/y[-2:]
    return float(dw[1]-dw[0])


def trial(key):
    pair,num = key.split("_")
    s = int(num)
    angles = d.TYPES[pair]
    def calculate(n):
        co = difference(angles,n)
        pred = co.copy()
        pred[1::2] /= np.tanh(d.MU*192)
        j = np.arange(4)
        delta = np.expm1(-.1*j)*(d.MU/s)**j
        changes = np.cumsum(pred*delta)
        base = slope(angles,s,0.,n)
        return dict(coefficients=co.tolist(),weak=base,slope=slope(angles,s,.1,n)-base,
                    series=changes.tolist())
    return dict(coarse=calculate(144),fine=calculate(208))


def reduce(rows,flags):
    old = json.loads(OLD.read_bytes())
    if old["flags"]:
        flags.append("original static flags")
    series = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        pair,num = key.split("_")
        a,b = v["coarse"],v["fine"]
        t = old["series"]["B_"+pair][num]
        weight = d.ALPHA/int(num)
        y = weight*np.array(b["series"])
        direct = t["208"]["drift"]
        series.setdefault(pair,{})[num] = dict(predicted=y.tolist(),observed=direct,
            observed_change=t["change"]["drift"],weak=weight*b["slope"],
            weak_change=weight*abs(a["slope"]-b["slope"]),remainder=weight*b["slope"]-y[-1],
            finite_difference=direct-weight*b["slope"])
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("shared-shift","shared_shift",{"profiles":sha(OLD),
        **{k:sha(scheduled.AREA/k) for k in ("log_dressing.py","record_audit.py")}},trial,reduce)
