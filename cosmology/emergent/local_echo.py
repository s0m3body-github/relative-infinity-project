"""Paired local and long signals and retained monotone prefixes."""
from . import scheduled, background_binding as u, scale_release as q
from rip_queue.data import sha
from scipy.interpolate import CubicSpline
import numpy as np


def local(t,x,y,clock):
    send = np.arange(0.,353.,16.)
    s = np.sign(y[0]-x[0])
    if not s or min(s*(y-x))<=0 or max(max(abs(np.diff(r)/np.diff(t))) for r in (x,y))>=1:
        raise ArithmeticError("invalid moving relay")
    to = np.interp(send,t,t-s*x)
    if max(to)>(t-s*y)[-1]:
        raise ArithmeticError("missing outward ray")
    event = np.interp(to,t-s*y,t)
    back = np.interp(event,t,t+s*y)
    if max(back)>(t+s*x)[-1]:
        raise ArithmeticError("missing return")
    end = np.interp(back,t+s*x,t)
    F = CubicSpline(t,clock)
    return .5*(F(end)-F(send))


def events(t,x,y,phase):
    s = np.sign(y[0]-x[0])
    a,b = local(t,x,y,phase),u.echo(t,s*x,phase,96)
    alt = local(t[::2],x[::2],y[::2],phase[::2])
    return dict(local=a.tolist(),long=b.tolist(),ratio=(a/b).tolist(),
                cadence=float(max(abs(alt-a))),separation=(s*(y-x))[::32].tolist())


def prefix(t,phase,amplitude,L):
    bad = np.flatnonzero(np.diff(phase)<=0.)
    last = int(bad[0]) if len(bad) else len(t)-1
    send = np.arange(0.,t[last]-2*L+.001,16.)
    if len(send)<2:
        raise ArithmeticError("insufficient valid record")
    radar = (np.interp(send+2*L,t,phase)-np.interp(send,t,phase))/(4*np.pi)
    return dict(failure=bool(len(bad)),last_monotone=float(t[last]),last_send=float(send[-1]),
                core=float(amplitude[last]),initial_core=float(amplitude[0]),radar=radar.tolist(),
                minimum_step=float(min(np.diff(phase))),growth=float(radar[-1]/radar[0]-1))


def trial(key):
    mode,pair,L,kind,load,n = key.split("_")
    if mode=="split":
        return u.trial(key,events)
    return q.trial("_".join((pair,L,kind,load,n)),2304,prefix)


def reduce(rows,flags):
    panels,series = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n] = v
    for tag,p in panels.items():
        if len(p)!=3:
            flags.append(tag+" incomplete")
            continue
        a,b,c = (p[n] for n in ("8","16","32"))
        row = series[tag] = {}
        if tag.startswith("split"):
            row["cadence"] = c["cadence"]
            for field in ("local","long","ratio","separation"):
                x,y,z = [np.array(q0[field])[:23] for q0 in (a,b,c)]
                low,last = (4*y-x)/3,(4*z-y)/3
                row[field] = dict(start=float(last[0]),end=float(last[-1]),
                            growth=float(last[-1]/last[0]-1),gap=float(max(abs(last-low))),
                            mesh=float(max(abs(last-z))),minimum=float(min(np.diff(last))))
        else:
            row["stop"] = [q0["last_monotone"] for q0 in (a,b,c)]
            if not all(q0["failure"] for q0 in (a,b,c)):
                flags.append(tag+" changed failure")
            size = min(len(q0["radar"]) for q0 in (a,b,c))
            x,y,z = [np.array(q0["radar"][:size]) for q0 in (a,b,c)]
            low,last = (4*y-x)/3,(4*z-y)/3
            row.update(last_send=16*(size-1),peak_time=int(16*np.argmax(last)),
                       valid_gap=float(max(abs(last-low))),peak=float(max(last)/last[0]-1),
                       amplitude_ratio=c["core"]/c["initial_core"],last=float(last[-1]/last[0]-1))
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("local-echo","local_echo",{k:sha(scheduled.AREA/k) for k in (
        "background_binding.py","scale_release.py","second_scale.py","field_fall.py",
        "background_binding_results.json","carrier.py")},trial,reduce)
