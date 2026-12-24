"""Direct long-range probe and a separate charge-moment prediction."""
from scipy.special import lambertw
import numpy as np
from rip_queue.data import sha
from . import scheduled, collective, remote_source as r, moment_response as mom

MU = r.b.d.MU


def predict(angles,load,L):
    a = np.array(angles)
    Z = MU*L/2
    F = 1-2*Z/np.sinh(2*Z)
    E = 4*np.sum(np.sin(a))
    I = np.sum((np.pi**2/3-a*a)/np.sin(a))
    w = float(lambertw(load*E/2/np.tanh(Z)).real)
    C = 1/(1+w)
    K = np.array([mom.K(x) for x in a])
    term = MU**2*np.exp(2*w)*((1+2*w)*C*K+C*C*I/E*(w*(3+2*w)/2-(1+2*w)/F))
    return dict(term=term.tolist(),F=float(F),w=w,R=float(1/(1+F*w/2)))


def reduce(rows,flags):
    panels,checks = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n] = v
        for field in ("energy_check","pressure","q_error","dq","error","tail_error"):
            val = abs(v[field]) if field!="tail_error" else abs(v["tail"]-v["charge"])
            checks[field] = max(checks.get(field,0.),val)
            if val>1.e-6:
                flags.append(k+" "+field)
    series,groups = {},{}
    for key,p in panels.items():
        if len(p)!=2:
            flags.append(key+" incomplete")
            continue
        t,l,s,L = key.split("_")
        pred = predict(r.b.TYPES[t],r.b.LOADS[l],int(L))
        def error(n,length):
            v = p[n]
            return np.array(v["rate"])-collective.convert(v["mechanical"],length)
        residual = error("240",int(L))
        mesh = abs(residual-error("176",int(L)))
        v = series[key] = dict(prediction=pred,isolated=error("240",None).tolist(),
            corrected=residual.tolist(),scaled=(residual*int(s)**2).tolist(),mesh=mesh.tolist(),
            remainder=(residual-np.array(pred["term"])/int(s)**2).tolist())
        groups.setdefault(s+"_"+L,{})[key]=v
    overall = {}
    for key,group in groups.items():
        if len(group)!=21:
            flags.append(key+" missing")
        def peak(field):
            val,k,i = max((abs(x),k,i) for k,v in group.items() for i,x in enumerate(v[field]))
            return dict(value=val,case=k,index=i)
        overall[key] = dict(groups=len(group),**{field:peak(field) for field in
                            ("isolated","corrected","scaled","remainder","mesh")})
    return dict(series=series,overall=overall,checks=checks)


if __name__=="__main__":
    scheduled.study("screen-moment","screen_moment",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","collective.py","common_probe.py","remote_source.py",
        "log_dressing.py","probe_range.py","moment_response.py","cancellation.py")},r.trial,reduce)
