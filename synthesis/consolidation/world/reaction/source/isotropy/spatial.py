"""Spatial generator and retarded torque for a compact source on either stencil."""
from math import ceil,pi,tau
import numpy as np
from . import fixed as f
from ..rotation.flux.isolated import pulse as p, release as prior

s,q,t,m = p.s,f.q,f.t,f.m
c = s.current


def source(model,n,w,shape,pl,normal):
    # Centre the compact source on a zero halo. The largest displacement
    # here is R+19, because the orbital adjustment is applied later.
    u = 2*(ceil(n/w)+21)
    basis,h = m.local.tensors(normal)
    profile = np.fft.fftshift(t.density(u,w*u/n,shape))
    taps = m.placement.taps(m.PLACES[pl])
    axes = (-3,-2,-1)
    def ft(x):
        return np.fft.rfftn(x,axes=axes)
    def inv(x):
        return np.fft.irfftn(x,s=(u,)*3,axes=axes)
    freq = np.fft.fftfreq(u)*tau
    theta = np.ix_(freq,freq,np.fft.rfftfreq(u)*tau)
    v = [4*np.sin(z/2)**2 for z in theta]
    factors = [m.filter_axis(model,v[j],v[(j+1)%3],v[(j+2)%3]) for j in range(3)]
    lam = sum(a*b*b for a,b in zip(v,factors))
    E = np.zeros((2,10,u,u,u))
    def shift(a,i):
        return sum(float(b)*np.roll(a,-j,axis=i) for j,b in taps.items())
    B = np.zeros((2,3,*lam.shape),complex)
    for k,(i,j) in enumerate(m.local.PAIRS):
        value = profile if i==j else shift(shift(profile,i),j)
        E[:,4+k] = value[None]*basis[:,i,j,None,None,None]
        S = ft(E[:,4+k])
        if i==j:
            B[:,i] += n*(np.exp(1j*theta[i])-1)*factors[i]*S
        else:
            for a,b in ((i,j),(j,i)):
                B[:,a] += n*(1-np.exp(-1j*theta[b]))*factors[b]*S
    E[:,1:4] = inv(B)
    E[:,0] = inv(sum(n*(1-np.exp(-1j*theta[i]))*factors[i]*B[:,i] for i in range(3)))
    del B
    axis = np.array(m.local.NORMALS[normal],float)
    axis /= np.linalg.norm(axis)
    # The transform of d_i times the even Laplacian kernel provides
    # sum_d c_d d_i exp(i k.d), including the long axis links.
    r = np.rint(np.fft.fftfreq(u)*u)
    k = inv(lam)
    derivative = [ft(x*k) for x in np.ix_(r,r,r)]
    cross = [axis[(i+1)%3]*derivative[(i+2)%3]-axis[(i+2)%3]*derivative[(i+1)%3]
             for i in range(3)]
    orbital = np.zeros_like(E)
    for k,z in enumerate(np.ix_(*([np.arange(u)-u//2]*3))):
        for j in range(10):
            if np.any(E[:,j]):
                orbital[:,j] += .25*(z+c.OFFSETS[j,k])*inv(ft(E[:,j])*cross[k])
    def spin(label):
        a = np.zeros_like(E)
        for i,j,x,y,z,b in c.component_rows(axis,label):
            if np.any(E[:,j]):
                a[:,i] += b*np.roll(E[:,j],(-x,-y,-z),axis=axes)
        return a
    return E,orbital,spin("pair"),spin("four")


def packet(model,n,w,shape,pl,normal):
    r = 2*ceil(n/w)+40
    M = 2*r
    h = m.local.tensors(normal)[1]
    E,orb,pair,four = source(model,n,w,shape,pl,normal)
    group = s.groups(M)
    lam,v = q.modes(model,n,w,shape,M)
    arrays = np.zeros((4,3,2,2,len(lam)))
    def ft(z):
        return np.fft.rfftn(z,s=(M,)*3,axes=(0,1,2))
    for i,beta in enumerate(c.METRIC):
        section = 0 if i==0 else (1 if i<=3 else 2)
        left = [ft(z) if np.any(z) else None for z in E[:,i]]
        for k,op in enumerate((E,orb,pair,four)):
            for b in range(2):
                if not np.any(op[b,i]):
                    continue
                right = left[b] if k==0 else ft(op[b,i])
                for a,A in enumerate(left):
                    if A is not None:
                        raw = A.real*right.real+A.imag*right.imag
                        arrays[k,section,a,b] += tau*beta*(n/M)**3*s.bin_sum(group,raw)
                del right
    power,orbital,s2,s4 = arrays
    er = power[:,:,::-1].copy()
    er[:,:,1] *= -1
    b = m.c.ALPHA+1/24 if model=="old" else float(m.inputs(model)[0])
    Z = np.stack((er-orbital,-s2,-s4,-4*b/n**2*lam*orbital))
    P = power[0]+lam*power[1]+lam**2*power[2]
    ideal = np.array([x*v["first"]+(1-x)*v[pl] for x in h])*lam**2
    err = max(abs(P[0,1]).sum(),abs(P[1,0]).sum(),
              abs(P[0,0]-ideal[0]).sum(),abs(P[1,1]-ideal[1]).sum())/abs(ideal).sum()
    return dict(r=r,h=h,lam=lam,Z=Z,power=power,P=P[[0,1],[0,1]],error=float(err))


def field(z,kernels,n,L):
    r = z["r"]
    i,j,k,_ = t.indices(2*r)
    g,d = [q.cosine(x)[i,j,k]*n**(-a) for x,a in zip(kernels,(2,4))]
    power,Z,lam = z["power"],z["Z"],z["lam"]
    A = power[0]@g
    B = power[0]@d+power[1]@g
    if L:
        B -= tau/L**3*np.eye(2)
    H = Z[0,0]@g
    return dict(C0=A,C1=B,H=H,adjusted=H+Z[3,0]@g,
                B=np.diag(B+power[2].sum(axis=-1)),
                D=np.diag(A+power[1].sum(axis=-1)+power[2]@lam))


def resample(r,N):
    # Interpolate orbit sums of even trigonometric polynomials, with
    # normalization and Nyquist multiplicity applied exactly once.
    i,j,k,mult = t.indices(N)
    weight = t.indices(2*r)[3]
    x = np.arange(r+1)
    mu = np.full(r+1,2.)
    mu[[0,-1]] = 1.
    T = ((np.cos(tau/N*np.outer(np.arange(N//2+1),x))*mu)
         @(np.cos(pi/r*np.outer(x,x))*mu))/N
    labels = s.groups(2*r)[:r+1,:r+1,:]
    def apply(u):
        a = (u/weight)[labels]
        for axis in range(3):
            a = np.moveaxis(np.tensordot(T,a,axes=(1,axis)),0,axis)
        return a[i,j,k]*mult
    return apply


def dynamic(z,model,n,N,step):
    a = m.clock(model,step)
    dt = 1/(n*a)
    nt = t.r.cycle_weights(n,a).shape[1]
    x,y,v,_ = t.indices(N)
    angle = 4*np.sin(pi*np.arange(N//2+1)/N)**2
    op = 2-q.symbol(model,angle[x],angle[y],angle[v])/a**2
    if op.min()<=-2:
        raise ArithmeticError("wave")
    apply = resample(z["r"],N)
    raw = np.vstack((z["P"],z["Z"].reshape(-1,len(z["lam"]))))
    weights = np.empty((len(raw),len(op)))
    for i,item in enumerate(raw):
        weights[i] = apply(item) if np.any(item) else 0.
    past,now = np.zeros_like(op),np.ones_like(op)
    out = np.zeros((nt,len(raw)))
    for i in range(1,nt):
        out[i] = weights@now*dt**2
        past,now = now,op*now-past
    return out[:,:2].T,out[:,2:].reshape(nt,4,3,2,2)


def check_field(x,y):
    return {k:float(max(abs(x[k]-y[k])))/q.SCALE[i] for i,k in enumerate(("B","D"))}
