"""Two supported waves, independently integrated, with exact vacuum continuation."""
from . import scheduled, common_probe as b
from rip_queue.data import sha
from scipy.integrate import solve_bvp, cumulative_trapezoid
from scipy.optimize import root
import numpy as np

GAPS = dict(half=np.log(2.),one=1.,far=4.,remote=12.,close=.25,
            near=.0625,tiny=.015625,small=.0078125)
CONTROLS = dict(base=(48,2.e-8),long=(64,2.e-8),fine=(64,1.e-9),odd=(64,2.e-8))


def angles(pair):
    return np.array([b.TYPES["XC"][int(c=="Y")] for c in pair])


def point(a,load,delta,odd=False):
    K = np.array([[1.,np.exp(-delta)],[np.exp(-delta),1.]])
    z = 2*load*np.sin(a)
    out = root(lambda x:x-z*np.exp(-K@x),z,tol=1.e-12)
    if max(abs(out.fun))>1.e-12:
        raise ArithmeticError("point residual")
    return out.x,np.linalg.solve(np.eye(2)+K*out.x,[1.,-1. if odd else 1.])


def held(a,load,delta,s,H,tol,incident,old=None,odd=False):
    mu = b.d.MU/s
    if delta<=2*H*mu:
        raise ValueError("overlapping material patches")
    def rhs(x,y,p):
        w,f,T = p.reshape(2,3).T
        A,B,h,r,Q,J = y.reshape(2,6,-1).transpose(1,0,2)
        ext = np.cosh(mu*x)-np.tanh(delta/2)*np.sinh(mu*x)
        if odd:
            ext = np.array([[1.],[-1.]])*(np.cosh(mu*x)-np.sinh(mu*x)/np.tanh(delta/2))
        m = np.exp(h+T[::-1,None]*np.exp(-delta+mu*(H+x))+incident*ext)
        D = A*A+B*B
        freq = w[:,None]-f[:,None]*x
        src = 2*m*(A*A-B*B)
        return np.stack((-B*(m+freq+D),A*(freq-m+D),mu*r,mu*h+load*src,D,x*D),
                        axis=1).reshape(12,-1)
    def bc(l,r,p):
        A,B,h,z,Q,J = l.reshape(2,6).T
        u,v,g,y,S,M = r.reshape(2,6).T
        return np.r_[B,v,z-h,y+g,g-p[2::3],Q,S-2*a,J,M]
    if old is None:
        x = np.arange(-8*H,8*H+1)/8
        m = np.full(2,np.exp(-1.5*load))
        u = np.array([b.d.p.c.profile(x,t,k,1.)[0] for t,k in zip(a,m)])
        source = 2*load*m*np.sin(a)
        h = -source[:,None]*np.exp(-mu*abs(x))
        Q = cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.)
        J = cumulative_trapezoid(x*abs(u)**2,x,axis=1,initial=0.)
        guess = np.stack((u.real,u.imag,h,-h*np.sign(x),Q,J),axis=1).reshape(12,-1)
        p = np.column_stack((m*np.cos(a),np.zeros(2),h[:,-1])).ravel()
    else:
        x,guess,p = old.x,old.y,old.p
    result = solve_bvp(rhs,bc,x,guess,p=p,tol=tol,max_nodes=32000)
    if not result.success or min(result.p[::3])<=0:
        raise ArithmeticError(result.message)
    return result


def trial(key,initial=None):
    pair,strength,gap,scale,control = key.split("_")
    H,tol = CONTROLS[control]
    odd = control=="odd"
    a,load,s,delta = angles(pair),b.LOADS[strength],int(scale),GAPS[gap]
    mu = b.d.MU/s
    sol = held(a,load,delta,s,H,tol,0.,initial)
    w,g,t = sol.p.reshape(2,3).T
    force = 4*a*g
    stress = 2*mu/load*np.prod(t)*np.exp(-delta+2*mu*H)
    def derivative(h):
        def read(drive):
            return np.log(held(a,load,delta,s,H,tol,drive,sol,odd).p[::3])
        return (read(h)-read(-h))/(2*h)
    coarse,fine = derivative(.0004),derivative(.0002)
    c = (4*fine-coarse)/3
    x,pred = point(a,load,delta,odd)
    contrast = c[0]-c[1]
    return dict(C=c.tolist(),prediction=pred.tolist(),error=(c-pred).tolist(),
        contrast=float(contrast),expected=float(pred[0]-pred[1]),slope=float(contrast/delta),
        point_slope=float((pred[0]-pred[1])/delta),increment=float(max(abs(c-fine))),
        raw=[coarse.tolist(),fine.tolist()],force=force.tolist(),stress=float(stress),
        stress_error=float(max(abs(force/stress-1))),frequency=w.tolist(),
        tail=float(abs(sol.y[::6][:,[0,-1]]).max()),nodes=len(sol.x),
        centre_error=float(max(abs(sol.y[5::6,-1]))))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,ctrl = key.rsplit("_",1)
        out.setdefault(tag,{})[ctrl] = v
        if v["centre_error"]>1.e-8 or v["stress_error"]>1.e-4:
            flags.append(key+" support")
    series = {}
    for k,j in out.items():
        if "fine" not in j:
            flags.append(k+" fine")
            continue
        row = dict(j["fine"])
        for left,right,name in (("fine","long","mesh"),("long","base","boundary")):
            if left in j and right in j:
                row[name] = float(max(abs(np.subtract(j[left]["C"],j[right]["C"]))))
        if "odd" in j:
            row["odd"] = j["odd"]["C"]
        series[k] = row
    a = angles("XY")
    x,_ = point(a,.15,0.)
    slope = float((x[1]-x[0])/(1+sum(x)))
    return dict(series=series,limiting_slope=slope)


if __name__=="__main__":
    scheduled.study("sharing","sharing",{k:sha(scheduled.AREA/k) for k in (
        "collective_forecast.md","common_probe.py","log_dressing.py","carrier.py")},trial,reduce)
