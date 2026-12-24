"""Continuation and alternate seeds on the original constrained equations."""
from . import scheduled, sharing as h, second_scale as ss
from types import SimpleNamespace
from scipy.integrate import cumulative_trapezoid
from rip_queue.data import sha
import numpy as np
import json


def initial(key,method):
    pair,strength,gap,scale,ctrl = key.split("_")
    H,tol = h.CONTROLS[ctrl]
    a,load,s,delta = h.angles(pair),h.b.LOADS[strength],int(scale),h.GAPS[gap]
    if method=="continue":
        sol = None
        for distance in (np.log(2.),.4,.2,.1,.05,.025,.0125):
            if distance<delta:
                break
            sol = h.held(a,load,distance,s,H,2.e-7,0.,sol)
        return sol
    mu = h.b.d.MU/s
    x = np.arange(-8*H,8*H+1)/8
    w,_ = h.point(a,load,delta)
    m = w/(2*load*np.sin(a))
    u = np.array([h.b.d.p.c.profile(x,t,k,1.)[0] for t,k in zip(a,m)])
    f = -w[:,None]*np.exp(-mu*abs(x))
    Q = cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.)
    J = cumulative_trapezoid(x*abs(u)**2,x,axis=1,initial=0.)
    y = np.stack((u.real,u.imag,f,-f*np.tanh(x),Q,J),axis=1).reshape(12,-1)
    return SimpleNamespace(x=x,y=y,p=np.column_stack((m*np.cos(a),np.zeros(2),f[:,-1])).ravel())


def trial(key):
    method,k = key.split("_",1)
    if method=="scale":
        return ss.trial(k)
    return h.trial(k,initial(k,method))


def reduce(rows,flags):
    def archived(stem):
        return json.loads((scheduled.AREA/(stem+"_results.json")).read_bytes())["rows"]
    old = archived("second_scale")
    held = archived("sharing")
    scale = {k[6:]:v for k,v in rows.items() if k.startswith("scale_")}
    delta = {v:max(abs(row[v]-old[k][v]) for k,row in scale.items() if "lost" not in row)
             for v in ("R","C","E")}
    delta["tail"] = max(abs(v["tail"]-v["charge"]) for v in scale.values() if "lost" not in v)
    matched,replaced = {},[]
    for key,v in rows.items():
        meth,k = key.split("_",1)
        if meth=="scale" or "lost" in v:
            continue
        if v["tail"]>1.e-5 or v["stress_error"]>1.e-4:
            flags.append(key+" far tail or force")
            continue
        other = rows.get("seed_"+k,{})
        if meth=="continue" and "C" in other:
            gap = float(max(abs(np.subtract(v["C"],other["C"]))))
            matched[k] = gap
            if gap>1.e-6:
                flags.append(k+" branch change")
        if "lost" in held[k] or held[k].get("stress_error",0)>1.e-4 or k in replaced and meth=="continue":
            held[k] = v
            if k not in replaced:
                replaced.append(k)
    return dict(previous_changes=delta,branches=matched,replaced=replaced,
                held=h.reduce(held,flags),scale=ss.reduce(scale,flags))


if __name__=="__main__":
    scheduled.study("collective-checks","collective_checks",{k:sha(scheduled.AREA/k) for k in (
        "sharing.py","sharing_results.json","second_scale.py","second_scale_results.json","test_second_scale.py",
        "test_sharing.py","collective_forecast.md","common_probe.py","log_dressing.py","carrier.py")},trial,reduce)
