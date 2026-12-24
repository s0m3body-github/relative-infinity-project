"""Remove the common dilation analytically before comparing calibrated clocks."""
from . import scheduled,log_dressing as d
from rip_queue.data import sha
import numpy as np


def rate(typ,s,length,n,b,strength=d.ALPHA):
    alpha = strength/s
    j,y,h,J,S,err = d.profile(d.TYPES[typ],s,alpha,b,n,length)
    m = len(y)
    F = J[:m,m:]
    tangent = d.linear(J,np.r_[-F@np.ones(j.n),alpha*(j.G@S)])
    dh = tangent[m:]
    A,B,w = j.split(y)
    dA,dB,dw = j.split(tangent[:m])
    ds = S*(1+dh)+4*np.exp(h+b)*np.sum(A*dA-B*dB,axis=0)
    dilation = (1+dh[0])*j.x*(alpha*(j.DG@S))
    residual = np.column_stack((dh-dh[0]-dilation,
                                j.I@(alpha*(j.DG@ds))-dilation))
    scaled = d.linear(J[:m,:m],-F@residual)[-2:]/w[:,None]
    local,integral = scaled[1]-scaled[0]
    return dict(integral=float(integral),local=float(local),direct=float(np.diff(dw/w)[0]),
                error=err,tail=float(np.max(abs(A[:,-1]))))


def trial(key):
    typ,s,length,n,degree = key.split("_")
    nodes,weights = np.polynomial.legendre.leggauss(int(degree))
    records = [rate(typ,int(s),int(length),int(n),b) for b in .05*(nodes+1)]
    values = {k:float(.05*(weights@[r[k] for r in records])) for k in ("integral","local","direct")}
    return dict(**values,tail=max(r["tail"] for r in records),error=max(r["error"] for r in records))


def reduce(rows,flags):
    out = {}
    for typ in ("AB","AC"):
        for s in (64,128):
            for length in (384,768):
                key = f"{typ}_{s}_{length}"
                panel = {k[len(key)+1:]:v for k,v in rows.items() if k.startswith(key+"_") and "lost" not in v}
                if len(panel)!=6:
                    flags.append(key+" incomplete")
                    continue
                fine = panel["288_8"]
                best = fine["integral"]
                out[key] = dict(change=best,mesh=abs(best-panel["224_8"]["integral"]),
                                quadrature=abs(best-panel["288_4"]["integral"]),
                                local=abs(best-fine["local"]),direct=fine["direct"],tail=fine["tail"])
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("scale-derivative","scale_derivative",{k:sha(scheduled.AREA/k) for k in (
        "common_scale_forecast.md","log_dressing.py","cancellation.py")},trial,reduce)
