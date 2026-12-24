"""Two more decades of load and an independent zero-load incident form factor."""
import numpy as np
from rip_queue.data import sha
from . import scheduled, field_fall as f


def passive(typ,L):
    p = f.ss.model(typ,L,0.)
    sol = f.ss.profile(p,4.e-10)
    r = f.ss.read(p,sol)
    x = sol.x
    a,w = np.polynomial.legendre.leggauss(8)
    d = np.diff(x)
    X = (x[:-1]+(a[:,None]+1)*.5*d).ravel()
    W = (w[:,None]*d).ravel()
    A,B,_,h,_,b,_ = sol.sol(X)
    j = 2*np.exp(h+b)*(A*A-B*B)+p.mu**2*np.exp(2*b)*h**2/p.alpha
    m = float(W@(X**2*j))
    return dict(R=r["R"],M=r["M"],E=r["E"],moment=m,series=1+m/(2*L*L*r["E"]))


def eta(x,y):
    return float(2*(x-y)/(x+y)) if abs(x+y)>1.e-18 else None


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,n = key.rsplit("_",1)
        panels.setdefault(tag,{})[n]=v
        # The checked parent receipt retains all fields at half-unit cadence.
        v["samples"] = {k:a[::16] for k,a in v.pop("data").items()}
        if v["energy"]>.01 or v["charge"]>1.e-7:
            flags.append(key+" drift")
    series,limits = {},{}
    for k in sorted(panels):
        if not k.endswith("plus") or "_X_" not in k:
            continue
        mode,_,L,d,_ = k.split("_")
        tag = "_".join((mode,L,d))
        if L not in limits:
            pp = [passive(t,int(L)) for t in "XY"]
            limits[L] = dict(profiles=pp,eta=eta(*(a["R"] for a in pp)),
                             moment=eta(*(a["series"] for a in pp)))
        def get(t,side,n):
            return panels["_".join((mode,t,L,d,side))][str(n)]
        try:
            refs = [get(t,"plus",32)["profile"]["probe"] for t in "XY"]
            data = series[tag] = dict(static=eta(*(a["R"] for a in refs)),
                        unweighted=eta(*(a["scale"] for a in refs)))
            for window in ("early","main","late"):
                a = data[window] = {}
                for channel in ("momentum","stress","position","reflector","radar","coordinate"):
                    values,gaps,background,positive = [],[],[],[]
                    for typ in "XY":
                        def read(side):
                            return np.array([get(typ,side,n)["windows"][window][channel] for n in (8,16,32)])
                        p,m,s = map(read,("plus","minus","silent"))
                        signed = (p-m)*.5
                        def extrap(v):
                            return float((4*v[2]-v[1])/3)
                        values.append(extrap(signed))
                        positive.append(extrap(p))
                        gaps.append(float(abs(4*signed[2]-5*signed[1]+signed[0])/3))
                        background.append(abs(extrap(s)))
                    den = abs(sum(values))
                    a[channel] = dict(x=values[0],y=values[1],eta=eta(*values),
                        plus=eta(*positive),sensitivity=2*sum(gaps)/den if den else None,
                        silence=2*max(background)/den if den else None)
        except KeyError:
            flags.append(tag+" incomplete")
    return dict(series=series,limits=limits)


if __name__=="__main__":
    scheduled.study("fall-limit","fall_limit",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","field_fall.py","second_scale.py","carrier.py","common_probe.py")},f.trial,reduce)
