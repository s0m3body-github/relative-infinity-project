"""Solve the variational boundary problem with both support multipliers."""
from . import scheduled, sharing as h, collective_checks as restored
from rip_queue.data import sha
from unittest.mock import patch
from scipy.integrate import solve_bvp
import numpy as np


def trial(key):
    typ,index,n,ctrl = key.split("_")
    index,n = int(index),int(n)
    delta = 2.**(-index) if index else np.log(2.)
    s = 8*2**index*n if index else n
    a = h.angles(typ)
    H,tol = h.CONTROLS[ctrl]
    mu = h.b.d.MU/s
    with patch.dict(h.GAPS,dict(test=delta)):
        seed = restored.initial(f"{typ}_strong_test_{s}_{ctrl}","seed")
    z = h.held(a,.15,delta,s,H,tol,0.,seed)
    w,f,T = z.p.reshape(2,3).T
    def rhs(x,y,p):
        dw,df,dT = p.reshape(2,3).T
        A,B,phi,_,_,_ = z.sol(x).reshape(2,6,-1).transpose(1,0,2)
        u,v,g,r,_,_ = y.reshape(2,6,-1).transpose(1,0,2)
        vac = np.exp(-delta+mu*(H+x))
        mass = np.exp(phi+T[::-1,None]*vac)
        dm = mass*(g+dT[::-1,None]*vac+np.cosh(mu*x)-np.tanh(delta/2)*np.sinh(mu*x))
        D,dD = A*A+B*B,2*(A*u+B*v)
        freq = w[:,None]-f[:,None]*x
        change = dw[:,None]-df[:,None]*x
        src = 2*dm*(A*A-B*B)+4*mass*(A*u-B*v)
        return np.stack((-v*(mass+freq+D)-B*(dm+change+dD),
                  u*(freq-mass+D)+A*(change-dm+dD),mu*r,mu*g+.15*src,dD,x*dD),
                  axis=1).reshape(12,-1)
    def bc(l,r,p):
        A,B,h0,z0,Q,J = l.reshape(2,6).T
        u,v,g,y,S,M = r.reshape(2,6).T
        return np.r_[B,v,z0-h0,y+g,g-p[2::3],Q,S,J,M]
    out = solve_bvp(rhs,bc,z.x,np.zeros_like(z.y),p=np.zeros(6),tol=tol,max_nodes=30000)
    if not out.success:
        raise ArithmeticError(out.message)
    c = out.p[::3]/w
    _,target = h.point(a,.15,delta)
    return dict(C=c.tolist(),difference=float(c[0]-c[1]),slope=float((c[0]-c[1])/delta),
                point=target.tolist(),point_slope=float((target[0]-target[1])/delta),
                tail=float(abs(z.y[::6][:,[0,-1]]).max()),delta=float(delta),scale=s)


def reduce(rows,flags):
    out = {}
    for typ in ("XY","YX","XX"):
        for j in range(12):
            choose = {k:v for k,v in rows.items() if k.startswith(f"{typ}_{j}_") and "lost" not in v}
            if not choose:
                continue
            data = {}
            for k,v in choose.items():
                n,mode = k.split("_")[-2:]
                data.setdefault(int(n),{})[mode] = v
            if any(len(z)!=3 for z in data.values()):
                flags.append(f"{typ} {j} incomplete")
                continue
            fine = [data[k]["fine"] for k in sorted(data)]
            row = dict(fine[-1])
            row["mesh"] = max(abs(v["fine"]["slope"]-v["long"]["slope"]) for v in data.values())
            row["boundary"] = max(abs(v["base"]["slope"]-v["long"]["slope"]) for v in data.values())
            if len(fine)==3:
                a,b,c = (v["slope"] for v in fine)
                n0,n1,n2 = sorted(data)
                row["limit"] = (n2*c-n1*b)/(n2-n1)
                row["range_gap"] = abs(row["limit"]-(n1*b-n0*a)/(n1-n0))
            out[f"{typ}_{j}"] = row
    for j in range(2,12):
        if all("limit" in out.get(f"XY_{i}",{}) for i in (j,j-1)):
            now = out[f"XY_{j}"]
            now["zero"] = 2*now["limit"]-out[f"XY_{j-1}"]["limit"]
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("sharing-tangent","sharing_tangent",{k:sha(scheduled.AREA/k) for k in (
        "sharing.py","collective_checks.py","collective_forecast.md","common_probe.py","log_dressing.py")},trial,reduce)
