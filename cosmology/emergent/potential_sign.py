"""Equal-energy potential sign controls. Retain the old falling-potential histories."""
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled, scale_release as q


def free(kind,t):
    return (-1 if kind=="rise" else 1)*np.log(np.cosh(np.asarray(t)/384.))


def launch(pair,L,n,kind,kap):
    a = q.launch(pair,L,n,"rolling",kap)
    a.rising = kind=="rise"
    return a


def initial(a):
    s = np.sum(2*(a.z[:,0].conj()*a.z[:,1]).real,axis=0)
    j = np.exp(a.h[0])*s+q.MU**2*a.h[0]**2/q.ALPHA
    return float((-1 if a.rising else 1)*a.nu**2-a.kap*j.mean())


def trial(key):
    pair,L,load,n = key.split("_")
    L,n = int(L),int(n)
    out = {}
    for kind in ("fall","rise"):
        a = launch(pair,L,n,kind,q.LOADS[load])
        rhs = initial(a)
        E = q.energy(a,n) if a.kap else None
        Q = np.sum(abs(a.z)**2,axis=(1,2))/n
        tap = [a.z[0,:,L*n//2].sum()]
        mean,speed = [0.],[0.]
        drift = loss = 0.
        q.step(a,n,1)
        kick = float(a.v[1].mean()*n)
        if kind=="fall":
            old = json.loads((scheduled.AREA/"scale_release_results.json").read_bytes())["rows"]
            row = old[f"{pair}_{L}_rolling_{load}_{n}"]
            out[kind] = dict(rhs=rhs,kick=kick,growth=row["growth"],energy=row["energy"],
                        charge=row["charge"],mean=row["mean"][-1],stop=576,vacuum=row["vacuum"])
            continue
        for i in range(1,576*4+1):
            q.step(a,n,n//4-int(i==1))
            tap.append(a.z[0,:,L*n//2].sum())
            if i%64==0:
                mean.append(float(a.h[1].mean()))
                speed.append(float(a.v[1].mean()))
                if E:
                    drift = max(drift,abs(q.energy(a,n)/E-1))
                loss = max(loss,float(max(abs(np.sum(abs(a.z)**2,axis=(1,2))/n-Q))))
        phase = -np.unwrap(np.angle(tap))
        bad = np.flatnonzero(np.diff(phase)<=0)
        end = int(bad[0]) if len(bad) else len(tap)-1
        radar = (phase[8*L:end+1:64]-phase[:max(0,end+1-8*L):64])/(4*np.pi)
        out[kind] = dict(rhs=rhs,kick=kick,growth=float(radar[-1]/radar[0]-1) if len(radar)>1 else None,
            stop=end/4,energy=drift,charge=loss,radar=radar.tolist(),mean=mean[-1],
            vacuum=float(max(abs(mean-free(kind,np.arange(0,577,16))))) if not a.kap else None,
            means=mean,speed=speed)
    return out


def reduce(rows,flags):
    panels,series = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        name,n = k.rsplit("_",1)
        panels.setdefault(name,{})[n]=v
        for kind,b in v.items():
            if b["charge"]>1.e-7 or (b["energy"] is not None and b["energy"]>.01) or (b["vacuum"] or 0.)>1.e-6:
                flags.append(k+" "+kind+" drift")
            if kind=="rise" and max(b["rhs"],b["kick"])>=0:
                flags.append(k+" sign")
    for tag,p in panels.items():
        if len(p)!=3:
            flags.append(tag+" incomplete")
            continue
        for kind in ("rise","fall"):
            panel = [p[n][kind] for n in ("8","16","32")]
            v = series[tag+"_"+kind] = dict(stop=[a["stop"] for a in panel])
            for key in ("rhs","kick","mean","growth"):
                if key=="growth" and min(v["stop"])<576:
                    continue
                a,b,c = [d[key] for d in panel]
                v[key] = dict(value=(4*c-b)/3,gap=abs(4*c-5*b+a)/3)
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("potential-sign","potential_sign",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","field_fall.py","scale_release.py","carrier.py","scale_release_results.json")},trial,reduce)
