"""Integrated finite-ring equilibrium rates on the earlier echo windows."""
import json
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid
from rip_queue.data import sha
from . import scheduled, scale_release as q, moment_link as m


def frequency(pair,L,scale):
    angles = np.array(q.PAIRS[pair])
    x = np.linspace(0.,L/2,1+int(np.ceil(5*L*max(1.,scale))))
    u = np.array([q.f.c.profile(x,k,scale,1.)[0] for k in angles])
    h = -.22*np.exp(-q.MU*scale*x)
    y = np.vstack((u.real,u.imag,cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.),h,-q.MU*scale*h))
    def rhs(x,z,w):
        A,B = z[:2],z[2:4]
        m,D = scale*np.exp(z[6]),A*A+B*B
        src = 2*m*(A*A-B*B).sum(axis=0)
        return np.vstack((-B*(m+w[:,None]+D),A*(w[:,None]-m+D),D,
                          z[7],(q.MU*scale)**2*z[6]+q.ALPHA*src))
    def bc(l,r,w):
        return np.r_[l[2:6],r[2:4],r[4:6]-angles,l[7],r[7]]
    sol = solve_bvp(rhs,bc,x,y,p=.8*scale*np.cos(angles),tol=5.e-9,max_nodes=32000)
    if not sol.success or min(sol.p)<=0:
        raise ArithmeticError(sol.message)
    return float(sol.p[0])


def trial(key):
    pair,L,kind,epoch,n = key.split("_")
    L = int(L)
    t = 0 if epoch=="start" else 576-2*L
    x,w = np.polynomial.legendre.leggauss(int(n))
    masses = np.cosh((t+L*(x+1))/384)**(-1 if kind=="rise" else 1)
    rates = np.array([frequency(pair,L,a) for a in masses])
    return dict(integral=float(L*(w@rates)),ideal=float(L*(w@masses)),
                closed=float(m.integrals(t,L)[int(kind=="fall")]),rates=rates.tolist())


def reduce(rows,flags):
    initial = json.loads((scheduled.AREA/"moment_link_results.json").read_bytes())["windows"]
    out = {}
    for case,data in initial.items():
        key = case[:-4]
        def prediction(n):
            def window(kind,epoch):
                return rows[f"{key}_{kind}_{epoch}_{n}"]["integral"]
            return np.array([window(k,"end")/window(k,"start") for k in ("rise","fall")])
        try:
            a,b = prediction(6),prediction(10)
        except KeyError:
            continue
        residual = data["measured"]-b
        out[case] = dict(prediction=b.tolist(),order=float(max(abs(a-b))),error=residual.tolist(),
            old=data["product_residual"],product=float(np.prod(b)),
            product_residual=float(data["product"]-np.prod(b)))
        if max(abs(a-b))>1.e-7:
            flags.append(case+" quadrature")
    return dict(comparison=out)


if __name__=="__main__":
    scheduled.study("rolling-window","rolling_window",{k:sha(scheduled.AREA/k) for k in (
        "moment_link.py","moment_link_results.json","scale_release.py","carrier.py",
        "potential_sign.md")},trial,reduce)
