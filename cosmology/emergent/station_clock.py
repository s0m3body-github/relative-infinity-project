"""Distinguish motion of the body from motion of the clock's environment."""
from . import scheduled, field_fall as f
from rip_queue.data import sha
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
import numpy as np


def fit(t,mark,rate,station,L):
    T = cumulative_trapezoid(rate/rate[0],t,initial=0.)
    r = abs(mark-station)
    keep = (t>=L)&(t<=3*L)
    if np.min((t-r)[keep])<0 or np.max((t+r)[keep])>t[-1]:
        raise ArithmeticError("missing signal endpoints")
    T0 = CubicSpline(t,T)
    plus,minus = T0((t+r)[keep]),T0((t-r)[keep])
    return f.acceleration((plus+minus)/2,-np.sign(station)*(plus-minus)/2)


def trial(key):
    mode,typ,scale,side,n = key.split("_")
    L,n = int(scale),int(n)
    sign = {"plus":1,"minus":-1,"silent":0}[side]
    d = 6*L
    p,x,z,h,v,prior = f.prepare(typ,mode,L,6,n,sign)
    profile = f.ss.profile(f.ss.model(typ,L,.0001 if mode=="tiny" else .001,2,mode=="one"))
    stations = np.array([-24,-16,-12,-8,-4,4,8,12,16,24])
    idx = len(x)//2+n*stations
    t = np.arange(16*L+1)/4.
    mark,pos,rate,cut = [],[],[],[]
    for i in range(len(t)):
        if i:
            f.advance(p,z,h,v,n,n//4)
        rate.append(np.exp(h[0,idx]+h[1,idx]))
        mark.append(f.mark(z[0],n))
        rho = np.sum(abs(z[0])**2,axis=0)
        pos.append(float(np.sum(x*rho)/np.sum(rho)))
        if i%4==0:
            cut.append(f.observe(p,x,z,h,v,n,d)["cut"])
    mark,pos,rate = map(np.array,(mark,pos,rate))
    keep = (t>=L)&(t<=3*L)
    momentum = np.polyfit(t[::4][keep[::4]],np.asarray(cut)[keep[::4]],1)[0]/prior["probe"]["M"]
    a = f.acceleration(t[keep],pos[keep])
    out = {}
    for station,r in zip(stations,rate.T):
        h0 = profile.sol(abs(station))
        base = profile.sol(abs(station-pos))
        rigid = np.exp(base[3]+base[5]-h0[3]-h0[5])
        gain = 1+abs(station)*(h0[4]+h0[6])
        measures = dict(actual=r,coordinate=np.ones_like(t),translated=rigid,removed=r/rigid)
        obj = {name:fit(t,mark,v,station,L) for name,v in measures.items()}
        obj.update(gain=float(gain),linear=a*gain,coarse=fit(t[::2],mark[::2],r[::2],station,L))
        out[str(station)] = obj
    return dict(momentum=float(momentum),position=a,stations=out,
                mark=mark[::16].tolist(),position_history=pos[::16].tolist())


def flatten(v):
    return dict(momentum=v["momentum"],position=v["position"],**{
        k+"_"+u:f0 for k,z in v["stations"].items() for u,f0 in z.items()})


def reduce(rows,flags):
    panels,series,eta = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n] = flatten(v)
    for k,p in panels.items():
        if len(p)!=3:
            flags.append(k+" mesh")
            continue
        a,b,c = [p[n] for n in ("8","16","32")]
        series[k] = {field:dict(limit=(4*c[field]-b[field])/3,
                         gap=abs(4*c[field]-5*b[field]+a[field])/3) for field in c}
    for k,p in series.items():
        if "_X_" not in k or not k.endswith("plus"):
            continue
        prefix,L = k.split("_X_")
        L = L.split("_")[0]
        def get(typ,side):
            return series.get("_".join((prefix,typ,L,side)))
        if any(get(t,o) is None for t in "XY" for o in ("plus","minus")):
            flags.append(k+" reflection")
            continue
        result = {}
        for field in p:
            if field.endswith("_gain"):
                continue
            def signed(t):
                l,r = (get(t,s)[field] for s in ("plus","minus"))
                return (l["limit"]-r["limit"])/2,(l["gap"]+r["gap"])/2
            (x,g),(y,h) = signed("X"),signed("Y")
            if abs(x+y)>1.e-16:
                result[field] = dict(eta=2*(x-y)/(x+y),sensitivity=2*(g+h)/abs(x+y),x=x,y=y)
        eta[prefix+"_"+L] = result
    return dict(series=series,eta=eta)


if __name__=="__main__":
    scheduled.study("station-clock","station_clock",{k:sha(scheduled.AREA/k) for k in (
        "field_fall.py","field_fall_results.json","second_scale.py","carrier.py","collective_forecast.md")},trial,reduce)
