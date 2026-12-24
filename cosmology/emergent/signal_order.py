"""Compose actual return events on subluminal, piecewise linear worldlines."""
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, background_binding as u, local_echo as e


def travel(t,x,y,send,offset=0.):
    # Equal t-x at emission and receipt, with optional image displacement.
    a,b = t-x,t-y
    if np.min(np.diff(a))<=0 or np.min(np.diff(b))<=0:
        raise ArithmeticError("noncausal mark")
    if min(send)<t[0] or max(send)>t[-1]:
        raise ArithmeticError("no emission")
    target = np.interp(send,t,a)+offset
    if min(target)<b[0] or max(target)>b[-1]:
        raise ArithmeticError("no return")
    return np.interp(target,b,t)


def order(t,x,y,clock,s,laps):
    sign = np.sign(y[0]-x[0])
    x,y = sign*x,sign*y
    if min(y-x)<=0 or max(y-x)>=96 or min(np.diff(clock))<=0:
        raise ArithmeticError("invalid signal path")
    def F(a):
        return travel(t,-y,-x,travel(t,x,y,a))
    def G(a):
        p = travel(t,x,x,a,96.)
        return p if laps==1 else travel(t,-x,-x,p,96.)
    a,b = G(F(s)),F(G(s))
    ca,cb = np.interp(a,t,clock),np.interp(b,t,clock)
    def h(z):
        return z+z**3/(clock[-1]-clock[0])**2
    return dict(a=a,b=b,dt=a-b,phase=ca-cb,recal=h(ca)-h(cb))


def changes(a,b):
    if min(a)<=0 or min(b)<=0:
        raise ArithmeticError("unreadable radar")
    B,N = np.log(a[-1]/a[0]),np.log(b[-1]/b[0])
    return dict(B=float(B),N=float(N),beta=float(B/N) if abs(N)>1.e-10 else None,
                relative=float(np.expm1(B-N)),low=float(min(a)),high=float(max(a)))


def signals(t,x,y,clock):
    old = e.events(t,x,y,clock)
    out = {}
    s = np.arange(0.,257.,16.)
    for name,p,r in (("marks",x,y),("rigid",x,x+y[0]-x[0]),("gap",0.*x,y-x)):
        for laps in (1,2):
            v = order(t,p,r,clock,s,laps)
            alt = order(t[::2],p[::2],r[::2],clock[::2],s,laps)
            for k in ("dt","phase"):
                v[k+"_sample"] = abs(alt[k]-v[k])
            out[name+str(laps)] = {k:a.tolist() for k,a in v.items()}
    return dict(events=out,local=old["local"],long=old["long"])


def trial(key):
    v = u.trial(key,signals)
    orig = json.loads((scheduled.AREA/"local_echo_results.json").read_bytes())["rows"][key]
    v["replay"] = float(max(max(abs(np.subtract(v[k],orig[k]))) for k in ("local","long")))
    return v


def reduce(rows,flags):
    out = {}
    for key in sorted({k.rsplit("_",1)[0] for k in rows}):
        panel = [rows[key+"_"+str(n)] for n in (8,16,32)]
        if any("lost" in p for p in panel):
            continue
        def ext(a,b,c):
            return (4*c-b)/3,abs(4*c-5*b+a)/3
        def trend(k):
            return ext(*(np.array(p[k]) for p in panel))[0]
        v = out[key] = dict(changes=changes(trend("local"),trend("long")),
                            replay=max(p["replay"] for p in panel))
        if v["replay"]>1.e-9:
            flags.append(key+" historical replay")
        for protocol in panel[0]["events"]:
            sets = [p["events"][protocol] for p in panel]
            result = v[protocol] = {}
            for k in ("dt","phase"):
                a,b,c = [np.array(data[k]) for data in sets]
                y,gap = ext(a,b,c)
                sens = gap+abs(y-c)+np.array(sets[2][k+"_sample"])+1.e-10
                signs = np.where(abs(y)>sens,np.sign(y),0).astype(int)
                result[k] = dict(values=y.tolist(),signs=signs.tolist(),
                        positive=int(sum(signs>0)),negative=int(sum(signs<0)),
                        low=float(min(y)),high=float(max(y)),sensitivity=float(max(sens)))
            for data in sets:
                dt = np.array(data["dt"])
                for measure in ("phase","recal"):
                    if np.any((abs(dt)>1.e-9)&(np.sign(dt)!=np.sign(data[measure]))):
                        flags.append(key+" "+protocol+" sign")
            if "opposite" in key and any(result["dt"]["signs"]):
                flags.append(key+" antipode")
    return dict(series=out,sends=list(range(0,257,16)))


if __name__=="__main__":
    scheduled.study("signal-order","signal_order",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","background_binding.py","local_echo.py","local_echo_results.json",
        "scale_release.py","second_scale.py","field_fall.py","carrier.py")},trial,reduce)
