"""Source torque by retarded convolution of the two compact tensor patterns."""
from math import tau,ceil
import numpy as np
from . import current, release as r
from .. import local as l, turn as t
from ... import combined as c

NAMES = ("pair","four","adjusted_pair","adjusted_four")


def groups(n):
    k = n//2-abs(np.arange(n)-n//2)
    x,y,z = np.ix_(k,k,k[:n//2+1])
    hi = np.maximum(np.maximum(x,y),z)
    lo = np.minimum(np.minimum(x,y),z)
    mid = x+y+z-hi-lo
    return hi*(hi+1)*(hi+2)//6 + mid*(mid+1)//2 + lo


def bin_sum(group,values):
    # The omitted negative last frequencies have equal real contraction.
    v = np.ascontiguousarray(values).copy()
    v[:,:,1:-1] *= 2
    return np.bincount(group.ravel(),weights=v.ravel())


def compact(n,w,shape,pl,normal):
    # Restrict to a common centred support with a zero halo for the generator.
    m = 2*(ceil(n/w)+10)
    if m>n:
        raise ValueError(n)
    basis,h = l.tensors(normal)
    k = (np.arange(m)-m//2)%n
    f = t.density(n,w,shape)[np.ix_(k,k,k)]
    S = np.empty((m,m,m,6,2))
    for j,(a,b) in enumerate(l.PAIRS):
        v = f if a==b else l.shift(l.shift(f,a,pl),b,pl)
        S[:,:,:,j,:] = v[...,None]*basis[:,a,b]
    B = l.divergence(S,True)*(n/m)
    A = l.divergence(B,False)*(n/m)
    E = np.concatenate((A[...,None,:],B,S),axis=3)
    E = np.ascontiguousarray(E.transpose(4,3,0,1,2))
    pair,four = [current.Meter(m,normal,x) for x in NAMES[:2]]
    orbital,sp2,sp4 = [],[],[]
    for z in E:
        _,g,s = pair.fields(z)
        orbital.append(g-s)
        sp2.append(s)
        sp4.append(four.fields(z)[2])
    return h,E,np.array(orbital),np.array(sp2),np.array(sp4)


def bank(n,w,shape,pl,normal):
    h,E,orb,pair,four = compact(n,w,shape,pl,normal)
    lam,d,o = t.modes(n,w,shape,pl,c.ALPHA)
    modes = (lam,*(x*d+(1-x)*o for x in h))
    group = groups(n)
    matrices = np.zeros((4,3,2,2,len(lam)))
    def fourier(z):
        return np.ascontiguousarray(np.fft.rfftn(z,s=(n,n,n),axes=(0,1,2)))
    for i,beta in enumerate(current.METRIC):
        section = 0 if i==0 else (1 if i<=3 else 2)
        left = [fourier(z) if np.any(z) else None for z in E[:,i]]
        for k,op in enumerate((E,orb,pair,four)):
            for b in range(2):
                if not np.any(op[b,i]):
                    continue
                right = left[b] if k==0 else fourier(op[b,i])
                for a,A in enumerate(left):
                    if A is None:
                        continue
                    values = A.real*right.real+A.imag*right.imag
                    matrices[k,section,a,b] += tau*beta*bin_sum(group,values)
                del right
    power,orbital,s2,s4 = matrices
    green = np.zeros_like(lam)
    green[1:] = 1/lam[1:]
    C0 = power[0]@green
    C1 = power[0]@(green**2)+power[1]@green-tau*np.eye(2)
    correction = C1+power[2].sum(axis=-1)
    target = np.diag([z.sum() for z in modes[1:]])
    # Right multiplication by the material generator R(q1,q2)=(-q2,q1).
    er = power[:,:,::-1].copy()
    er[:,:,1] *= -1
    adjusted = 4*(c.ALPHA+1/24)/n**2*lam*orbital
    # The spin transfer is -<U,spin F>. Keep it as a separate reading.
    Z = np.stack((er-orbital,-s2,-s4,-adjusted))
    return dict(modes=modes,Z=Z,C0=C0,C1=C1,inertia_gap=r.peak(correction-target))


def kernels(bank,n,step):
    a = c.TIMES[step]
    dt = 1/(n*a)
    nt = t.r.cycle_weights(n,a).shape[1]
    lam = bank["modes"][0]
    Z = bank["Z"]
    zero = Z[:,0,:,:,1:]@(1/lam[1:])
    K = np.zeros((nt,*Z.shape[:-1]))
    flat = Z.reshape(-1,len(lam))
    prev,now = np.zeros_like(lam),np.ones_like(lam)
    op = 2-dt**2*lam
    for i in range(1,nt):
        K[i] = (flat@now).reshape(Z.shape[:-1])*dt**2
        prev,now = now,op*now-prev
    return K,zero,t.kernel(bank["modes"],dt,nt)


def cross_rate(p,M):
    return t.cross(p,np.einsum("ab,tbp->tap",M,p))


def compare(bank,n,step,index,prepared=None):
    a = c.TIMES[step]
    dt,mass = 1/(n*a),t.r.MASSES[index]
    K,zero,k = kernels(bank,n,step) if prepared is None else prepared
    z = t.response(bank["modes"],n,a,mass,prepared=k,paths=True)
    q = z["q"][:-1]
    v = np.zeros_like(q)
    v[1:] = z["velocity"][:-1]
    F = np.stack((q,-v,z["acc"]),axis=1)
    start = F[0].copy()
    start[1:] = 0.
    drive = F-start
    # Rows of the causal convolution act on earlier source vectors.
    history = np.zeros((len(q),4,3,2,len(r.LAUNCH)))
    history[:,:,0] = np.einsum("iab,ap->ibp",zero,q[0])
    for j in range(1,len(q)):
        history[j] += np.einsum("ticab,tcap->icbp",K[1:j+1],drive[j-1::-1])
    scale = dt/(mass*t.OMEGA)
    terms = np.cumsum(np.einsum("ticbp,tcbp->ticp",history,F)*scale,axis=0)
    static = -np.cumsum(cross_rate(q,bank["C0"])+cross_rate(v,bank["C1"]),axis=0)*scale
    curves,parts = [],[]
    for rule in range(4):
        spin = terms[:,1+rule%2]
        channels = terms[:,0]+spin
        if rule>=2:
            channels += terms[:,3]
        source = channels.sum(axis=1)
        curves.append(np.stack((source,static,spin.sum(axis=1),source+static),axis=-1))
        parts.append(channels)
    return dict(curves=np.array(curves),parts=np.array(parts),inertia_error=bank["inertia_gap"]/mass)
