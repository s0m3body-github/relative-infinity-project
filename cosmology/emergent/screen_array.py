"""An arbitrary load matrix and constrained extended waves with vacuum gaps."""
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_bvp, cumulative_trapezoid
from rip_queue.data import sha
from . import scheduled, sharing as h


def matrix(z,p,length=None):
    dist = abs(p[:,None]-p[None,:])
    G = np.exp(-dist)
    if length is not None:
        r = dist%length
        G = (np.exp(-r)+np.exp(r-length))/(-np.expm1(-length))
    sol = root(lambda u:u+G@(z*np.exp(u)),np.zeros_like(z),tol=1.e-12)
    if max(abs(sol.fun))>1.e-11:
        raise ArithmeticError("load residual")
    x = z*np.exp(sol.x)
    return x,np.linalg.solve(np.eye(len(p))+G*x,np.ones(len(p)))


def extended(a,load,delta,s,H,tol):
    mu = h.b.d.MU/s
    N = len(a)
    if 2*mu*H>=delta:
        raise ValueError("overlapping supports")
    pos = np.arange(N)*delta
    z = 2*load*np.sin(a)
    loads,pred = matrix(z,pos)
    sep = pos[:,None]-pos[None,:]
    bridge = np.exp(-abs(sep)+mu*H)
    left,right = np.tril(bridge,-1),np.triu(bridge,1)
    def boundary(l,r,p):
        A,B,u,v,Q,J = l.reshape(N,6).T
        F,G,w,g,S,T = r.reshape(N,6).T
        _,_,lt,rt = p.reshape(N,4).T
        return np.r_[B,G,v-u,g+w,Q,S-2*a,J,T,u-lt,w-rt]
    def solve(inc,seed):
        def rhs(x,y,p):
            w,f,lt,rt = p.reshape(N,4).T
            A,B,b,r,Q,J = y.reshape(N,6,-1).transpose(1,0,2)
            others = (left@rt)[:,None]*np.exp(-mu*x)+(right@lt)[:,None]*np.exp(mu*x)
            m = np.exp(inc+b+others)
            freq,D = w[:,None]-f[:,None]*x,A*A+B*B
            src = 2*m*(A*A-B*B)
            return np.stack((-B*(m+freq+D),A*(freq-m+D),mu*r,mu*b+load*src,D,x*D),
                            axis=1).reshape(6*N,-1)
        x,y,p = seed
        sol = solve_bvp(rhs,boundary,x,y,p=p,tol=tol,max_nodes=19000)
        if not sol.success or min(sol.p[::4])<=0:
            raise ArithmeticError(sol.message)
        return sol
    x = np.arange(-8*H,8*H+1)/8
    m = loads/z
    u = np.array([h.b.d.p.c.profile(x,t,k,1.)[0] for t,k in zip(a,m)])
    b = -loads[:,None]*np.exp(-mu*abs(x))
    Q = cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.)
    J = cumulative_trapezoid(x*abs(u)**2,x,axis=1,initial=0.)
    y = np.stack((u.real,u.imag,b,-b*np.sign(x),Q,J),axis=1).reshape(6*N,-1)
    p = np.column_stack((m*np.cos(a),np.zeros(N),b[:,0],b[:,-1])).ravel()
    sol = solve(0.,(x,y,p))
    w,f,lt,rt = sol.p.reshape(N,4).T
    # Positive force toward increasing position.
    pair = 2*mu/load*np.triu(np.exp(-abs(sep)+2*mu*H)*rt[:,None]*lt[None,:],1)
    force = pair.sum(axis=1)-pair.sum(axis=0)
    def diff(t):
        def rates(b):
            return np.log(solve(b,(sol.x,sol.y,sol.p)).p[::4])
        return (rates(t)-rates(-t))/(2*t)
    coarse,fine = diff(.0004),diff(.0002)
    c = (4*fine-coarse)/3
    return dict(C=c.tolist(),target=pred.tolist(),contrast=float((c[0]+c[-1])/2-c[1]),
        predicted=float((pred[0]+pred[-1])/2-pred[1]),error=float(max(abs(c-pred))),
        mirror=float(abs(c[0]-c[-1])),increment=float(max(abs(c-fine))),
        frequency=w.tolist(),support=(4*a*f).tolist(),forces=force.tolist(),
        stress=float(max(abs(force-4*a*f))/max(abs(force))),
        tail=float(abs(sol.y[::6][:,[0,-1]]).max()),centre=float(max(abs(sol.y[5::6,-1]))))


def trial(key):
    typ,load,kind,s,ctrl = key.split("_")
    return extended(h.angles(typ),h.b.LOADS[load],h.GAPS[kind],int(s),*h.CONTROLS[ctrl])


def reduce(rows,flags):
    panels,series = {},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,ctrl = k.rsplit("_",1)
        panels.setdefault(tag,{})[ctrl]=v
        typ = tag.split("_")[0]
        if v["stress"]>1.e-4 or v["tail"]>1.e-5 or v["centre"]>1.e-8:
            flags.append(k+" boundary or stress")
        if typ==typ[::-1] and v["mirror"]>1.e-7:
            flags.append(k+" mirror")
        if len(set(typ))==1 and v["contrast"]<=0:
            flags.append(k+" order")
    for tag,p in panels.items():
        if len(p)<3:
            flags.append(tag+" incomplete")
            continue
        v = series[tag] = dict(p["fine"])
        for a,b,name in (("fine","long","mesh"),("long","base","patch")):
            v[name] = float(max(abs(np.subtract(p[a]["C"],p[b]["C"]))))
    return dict(series=series)


if __name__=="__main__":
    scheduled.study("screen-array","screen_array",{k:sha(scheduled.AREA/k) for k in (
        "order_forecast.md","sharing.py","log_dressing.py","common_probe.py","carrier.py")},trial,reduce)
