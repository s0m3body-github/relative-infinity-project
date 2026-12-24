"""Separate two zero-frequency coefficients from the retarded field at fixed pitch."""
import numpy as np
from .. import release as r, combined as c
from . import turn as t


def volume(n,width,shape,place,side,step):
    a = c.TIMES[step]
    dt = 1/(n*a)
    nt = r.cycle_weights(n,a).shape[1]
    lam,d,o = t.modes(n*side,width*side,shape,place,c.ALPHA)
    lam /= side**2
    d /= side**3
    o /= side**3
    weights = np.array([d,o,d*lam**2,o*lam**2])
    if t.coupling((lam,d,o),n,a)[1]<=0:
        raise ArithmeticError("unstable field")
    z = np.zeros((4,nt+1))
    op = 2-dt**2*lam
    prev,now = np.zeros_like(lam),np.ones_like(lam)
    for i in range(1,nt+1):
        z[:,i] = weights@now
        prev,now = now,op*now-prev
    return dict(B=np.array([d.sum(),o.sum()]),D=np.array([d@lam,o@lam]),
                P=dt**2*z[2:],K=z[:2],dt=dt)


def history(z,B,D,mass):
    dt,P = z["dt"],z["P"]
    # Solve both bearings and the two launch senses by linearity.
    count = P.shape[1]-1
    x = np.zeros((count+1,2,2))
    x[0,:,0] = 1.
    v = np.zeros((count,2,2))
    Q = np.zeros_like(x)
    for j in range(count):
        force = -mass*r.OMEGA**2*x[j]-D[:,None]*Q[j]
        if j==0:
            force[:,1] += mass*r.OMEGA/dt
        else:
            force += np.einsum("it,tih->ih",P[:,1:j+1],Q[j-1::-1])
        v[j] = v[j-1]+dt*force/(mass-B[:,None])
        x[j+1] = x[j]+dt*v[j]
        Q[j+1] = x[j+1]-x[0]
    q,u = [np.einsum("tih,ihp->tip",w,t.starts()) for w in (x,v)]
    return q,t.cross(q[:-1],u)/r.OMEGA


def peak(x):
    return float(np.max(np.abs(x)))


def native(z,mass,q,J):
    # The original displacement recurrence needs only the two diagonal weights.
    k = np.vstack((z["K"],np.zeros_like(z["K"][0])))
    x,v,*_ = t.histories(z["dt"],mass,mass-z["B"],k)
    return max(peak(q-x),peak(J-t.cross(x[:-1],v)/r.OMEGA))


def compare(x,y,mass):
    assert x["dt"]==y["dt"]
    small = history(x,x["B"],x["D"],mass)
    large = history(y,y["B"],y["D"],mass)
    def delta(p,q):
        return [peak(u-v) for u,v in zip(p,q,strict=True)]
    def rest(pair):
        a = pair[1][:,4]
        return float(a[np.argmax(abs(a))])
    return dict(small=rest(small),large=rest(large),raw=delta(small,large),
                B=delta(history(x,y["B"],x["D"],mass),large),
                D=delta(history(x,x["B"],y["D"],mass),large),
                both=delta(history(x,y["B"],y["D"],mass),large),
                reverse=delta(history(y,x["B"],x["D"],mass),small),
                kernel=peak(x["P"]-y["P"])/(mass*r.OMEGA**2),
                dB=(y["B"]-x["B"]).tolist(),dD=(y["D"]-x["D"]).tolist())
