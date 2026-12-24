"""Spatial angular measurements with a second orbital correction and longer half shifts."""
from math import pi,tau
import numpy as np
from . import spatial as v

m,t = v.m,v.t
PRIOR = ("raw_pair","raw_four","adjusted_pair","adjusted_four")
SPINS = dict(pair=1,four=2,six=4,eight=5)


def radial(model):
    if model=="old":
        return m.c.ALPHA+1/24,0
    b,_,_,d = m.inputs(model)
    return b,d


def coefficient(model):
    b,d = radial(model)
    return 21*b*b-6*d


def rotate(source,axis,sites):
    normal = np.array(m.local.NORMALS[axis],float)
    normal /= np.linalg.norm(normal)
    coeff = np.zeros((10,10))
    for i,j,_,_,_,x in v.c.component_rows(normal,"pair"):
        coeff[i,j] += x
    a = m.placement.taps(sites)
    out = np.zeros_like(source)
    for i,j in zip(*np.nonzero(coeff)):
        x = source[j]
        if np.any(x):
            for k,g in enumerate(v.c.OFFSETS[i]-v.c.OFFSETS[j]):
                if g:
                    x = sum(float(b)*np.roll(x,-int(2*g)*s,axis=k) for s,b in a.items())
            out[i] += coeff[i,j]*x
    return out


def spectra(E,axis,n,r,orders=(6,8)):
    M = 2*r
    group = v.s.groups(M)
    out = np.zeros((len(orders),3,int(group.max())+1))
    rhs = [rotate(E[1],axis,j) for j in orders]
    def ft(x):
        return np.fft.rfftn(x,s=(M,)*3,axes=(0,1,2))
    for i,beta in enumerate(v.c.METRIC):
        if not i or not np.any(E[0,i]):
            continue
        left = ft(E[0,i])
        for j,y in enumerate(rhs):
            if np.any(y[i]):
                right = ft(y[i])
                raw = left.real*right.real+left.imag*right.imag
                out[j,1 if i<=3 else 2] -= tau*beta*(n/M)**3*v.s.bin_sum(group,raw)
                del right,raw
    return out


def dynamic(z,spin,model,n,N,step):
    a = m.clock(model,step)
    nt = t.r.cycle_weights(n,a).shape[1]
    i,j,k,_ = t.indices(N)
    p = 4*np.sin(pi*np.arange(N//2+1)/N)**2
    op = 2-v.q.symbol(model,p[i],p[j],p[k])/a**2
    if op.min()<=-2:
        raise ArithmeticError("wave")
    apply = v.resample(z["r"],N)
    # The source rotation itself has both off-diagonals. All spatial
    # rotations commute with the return and are skew in its signed metric.
    small = np.concatenate((z["Z"][:,:,0,1],spin))
    raw = np.vstack((z["P"],small.reshape(-1,len(z["lam"])),z["Z"][0,:,1,0]))
    weights = np.empty((len(raw),len(op)))
    for i,item in enumerate(raw):
        weights[i] = apply(item) if np.any(item) else 0.
    past,now = np.zeros_like(op),np.ones_like(op)
    out = np.zeros((nt+1,len(raw)))
    for i in range(1,nt+1):
        out[i] = weights@now/(n*a)**2
        past,now = now,op*now-past
    K = np.zeros((nt+1,7,3,2,2))
    K[:,:6,:,0,1] = out[:,2:-3].reshape(-1,6,3)
    K[:,:6,:,1,0] = -K[:,:6,:,0,1]
    K[:,0,:,1,0] = out[:,-3:]
    # Multiply by Lambda on the wave grid via the sine recurrence.
    factor = float(coefficient(model)/(4*radial(model)[0]))
    K[1:-1,6] = factor*a*a*(2*K[1:-1,3]-K[:-2,3]-K[2:,3])
    H = factor/n**2*z["Z"][3,0].sum(axis=-1)
    return out[:nt,:2].T,K[:nt],H


def histories(n,step,mass,P,K,H,cal):
    raw = v.p.measure(n,step,mass,(P,K[:,:4]),cal,cal)
    x,vel,acc,_ = raw
    incoming = np.zeros_like(vel)
    incoming[1:] = vel[:-1]
    F = np.stack((x,-incoming,acc),axis=1)
    drive = F.copy()
    drive[:,0] -= x[0]
    history = np.zeros((len(x),7,3,*x.shape[1:]))
    history[:,0,0] = cal["H"].T@x[0]
    history[:,3,0] = (cal["adjusted"]-cal["H"]).T@x[0]
    history[:,6,0] = H.T@x[0]
    for j in range(1,len(x)):
        history[j] += np.einsum("ticab,tcap->icbp",K[1:j+1],drive[j-1::-1])
    scale = 1/(n*v.s.c.TIMES[step]*mass*t.OMEGA)
    parts = np.cumsum(np.einsum("ticbp,tcbp->ticp",history,F)*scale,axis=0)
    static = -np.cumsum(np.stack((v.s.cross_rate(x,cal["C0"]),
                                  v.s.cross_rate(incoming,cal["C1"])),axis=2),axis=0)*scale
    channels = {}
    base = parts[:,0]
    for orbital,index in (("raw",None),("adjusted",3),("extended",6)):
        if index is not None:
            base = base+parts[:,index]
        for name,i in SPINS.items():
            terms = (base+parts[:,i]).transpose(0,2,1)
            channels[orbital+"_"+name] = np.concatenate((terms,static),axis=2)
    return raw,channels
