"""Compute both susceptibilities without differencing nearby stationary solutions."""
import json
import numpy as np
from scipy.integrate import solve_bvp
from rip_queue.data import sha
from . import moment_link as m, scheduled


def tangent(z,kind,key,tol):
    alpha = 0. if kind=="bare" else .0375
    p = 0 if kind=="omit" else 2
    def rhs(x,y,v):
        A,B,_,h,_ = z.sol(x)
        u,r,_,k,l = y
        w = z.p[0]
        b = m.weight(key,x) if key else 0.
        M,D = np.exp(h),A*A+B*B
        dM,dD = M*(k+b),2*(A*u+B*r)
        dj = 2*dM*(A*A-B*B)+4*M*(A*u-B*r)
        return np.vstack((-r*(M+w+D)-B*(dM+v[0]+dD),
            u*(w-M+D)+A*(v[0]-dM+dD),dD,l,.25**2*(k+p*b*h)+alpha*dj))
    def bc(a,b,v):
        return np.array([a[1],a[2],a[4],b[1],b[2]-(key is None),b[4]+.25*b[3]])
    r = solve_bvp(rhs,bc,z.x,np.zeros_like(z.y),p=[0.],tol=tol,max_nodes=42000)
    if not r.success:
        raise ArithmeticError(r.message)
    return r


def trial(key):
    label,kind,mode = key.split("_")
    H,tol = (80,7.e-9) if mode=="short" else (112,3.e-10)
    z = m.solve(m.ANGLES[label],kind,H,tol)
    base = m.measure(z,kind)
    q = tangent(z,kind,None,tol)
    nodes,weights = np.polynomial.legendre.leggauss(7)
    d = np.diff(q.x)
    x = (q.x[:-1]+(nodes[:,None]+1)*d/2).ravel()
    W = (weights[:,None]*d).ravel()
    A,B,_,h,_ = z.sol(x)
    u,r,_,k,_ = q.sol(x)
    dj = 2*np.exp(h)*(k*(A*A-B*B)+2*(A*u-B*r))
    if kind=="full":
        dj += 2*.25**2*h*k/.0375
    out = dict(w=float(z.p[0]),dw=float(q.p[0]),E=float(base["E"]),M=float(base["M"]))
    for key in m.PROBES:
        f = tangent(z,kind,key,tol)
        actual = f.p[0]/z.p[0]
        pred = W@(dj*m.weight(key,x))/(4*z.p[0])
        out[key] = dict(clock=float(actual),moment=float(pred),error=float(actual-pred),
                        ratio=float(base["source"][key]/base["M"]))
    return out


def reduce(rows,flags):
    initial = json.loads((scheduled.AREA/"moment_link_results.json").read_bytes())["rows"]
    error = change = clock = broad = 0.
    pairs = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        label,kind,mode = key.split("_")
        if mode=="long":
            first = rows[label+"_"+kind+"_short"]
            if "lost" in first:
                continue
            diff = initial[label+"_"+kind+"_fine"]
            for t in m.PROBES:
                error = max(error,abs(v[t]["error"]))
                change = max(change,abs(first[t]["clock"]-v[t]["clock"]))
                clock = max(clock,abs(diff[t]["clock"]-v[t]["clock"]))
            if kind=="bare":
                broad = max(broad,abs(v["curvature"]["clock"]-m.bare(m.ANGLES[label])[1]))
            if kind!="omit" and abs(v["uniform"]["clock"]-1)>1.e-7:
                flags.append(key+" scale")
    if max(error,broad)>1.e-7:
        flags.append("derivative")
    for kind in ("bare","full","omit"):
        for label in ("B","C"):
            a,b = [rows[k+"_"+kind+"_long"] for k in ("A",label)]
            if "lost" in a or "lost" in b:
                continue
            def gap(t,k):
                return b[t][k]-a[t][k]
            pairs[kind+label] = dict(dK=gap("curvature","clock"),dB=gap("curvature","ratio"),
                leading64=gap("curvature","ratio")/4096,finite64=gap("64","ratio"),
                uniform=gap("uniform","clock"),finite_clock64=gap("64","clock"))
    return dict(pairs=pairs,max_error=error,mesh=change,finite_increment=clock,max_bare=broad)


if __name__=="__main__":
    scheduled.study("moment-tangent","moment_tangent",{k:sha(scheduled.AREA/k) for k in (
        "crossed_forecast.md","moment_link_results.json","moment_link.py","test_moment_link.py",
        "carrier.py")},trial,reduce)
