"""Static Green functions at the original pitch, including the isolated limit."""
from math import ceil, pi, tau
import numpy as np
from .. import response as s
from ... import local as l
from .... import links


def symbol(x,y,z):
    return sum(u*links.factor(u,x+y+z,s.c.ALPHA)**2 for u in (x,y,z))


def infinite(radius,order):
    """Octant averages of 1/lambda and (exp(ik.d)-1)/lambda^2."""
    u,w = np.polynomial.legendre.leggauss(order)
    u,w = (u+1)/2,w/2
    m = radius+1
    angle = pi*np.outer(u,np.arange(m))
    a,b = np.empty((2,order,m,m))
    const = np.empty(order)
    weight = np.outer(w,w)
    for i,x in enumerate(u):
        # x is the largest of the three scaled wave numbers.
        p = 4*np.sin(.5*pi*x*u)**2
        lam = symbol(4*np.sin(.5*pi*x)**2,p[:,None],p[None,:])
        t = w[i]*x*x*weight/lam
        c = np.cos(x*angle)
        a[i] = c.T@t@c
        # The two subtractions precede integration, even near the singular point.
        t /= lam
        delta = -2*np.sin(.5*x*angle)**2
        b[i] = delta.T@t@c + (t.sum(axis=0)@delta)[None,:]
        const[i] = t.sum()
    def finish(v):
        return (np.cos(angle.T)@v.reshape(order,-1)).reshape(m,m,m)
    def cyclic(v):
        return v+v.transpose(1,2,0)+v.transpose(2,0,1)
    shift = (-2*np.sin(.5*angle.T)**2)@const
    return cyclic(finish(a)),cyclic(finish(b)+shift[:,None,None])


def periodic(radius,sites):
    """Exact finite Fourier sum with both uniform modes omitted."""
    if sites%2:
        raise ValueError(sites)
    p = 4*np.sin(pi*np.arange(sites//2+1)/sites)**2
    lam = symbol(*np.ix_(p,p,p))
    lam[0,0,0] = np.inf
    idx = np.arange(radius+1)%sites
    def transform(v):
        for i in range(3):
            v = np.fft.irfft(v,n=sites,axis=i).take(idx,axis=i)
        return v
    a = transform(1/lam)
    b = transform(1/lam**2)
    return a,b-b[0,0,0]


def identity(a,b,sites):
    """Apply the signed stencil in real space with even reflections."""
    u = np.arange(len(a)-3)
    v = np.stack((a,b))
    out = np.zeros((2,)+(len(u),)*3)
    for d,w in links.stencil(s.c.ALPHA).items():
        ix = np.ix_(*(abs(u+i) for i in d))
        out -= float(w)*v[(slice(None),*ix)]
    if sites:
        out[0] += 1/sites**3
    out[0,0,0,0] -= 1
    out[1] -= a[:-3,:-3,:-3]
    return [l.peak(w) for w in out]


def fold(corr,radius):
    # The kernel is even on each axis. Fold negative separations once per axis.
    for axis in (2,3,4):
        v = corr.swapaxes(2,axis)
        head = v[:,:,:radius+1].copy()
        head[:,:,1:] += v[:,:,:radius:-1]
        corr = head.swapaxes(2,axis)
    return corr.reshape(2,2,-1)


class Source:
    def __init__(self,n,w,shape,place,normal):
        self.n = n
        self.radius = 2*ceil(n/w)+12
        _,E,orb,_,_ = s.compact(n,w,shape,place,normal)
        A,B,S = E[:,0],E[:,1:4],E[:,4:]
        G = orb[:,0]
        Z = np.stack((A[1],-A[0]))-G
        # Every contributing separation, including the generator, fits before wrap.
        size = (2*self.radius+1,)*3
        def ft(x):
            return np.fft.rfftn(x,s=size,axes=(-3,-2,-1))
        def corr(v):
            return fold(np.fft.irfftn(v,s=size,axes=(-3,-2,-1)),self.radius)
        a,z = ft(A),ft(Z)
        self.aa = corr(a[:,None].conj()*a[None,:])
        self.az = corr(a[:,None].conj()*z[None,:])
        b = ft(B)
        self.bb = corr(np.einsum("icxyz,jcxyz->ijxyz",b.conj(),b))
        def gram(x,y):
            return x.reshape(2,-1)@y.reshape(2,-1).T
        self.orbital = -4*(s.c.ALPHA+1/24)*pi*n*gram(A,G)
        weighted = S*l.MULT[None,:,None,None,None]
        m = S.shape[-1]
        lap = l.lap(S.transpose(2,3,4,0,1)).transpose(3,4,0,1,2)*(n/m)**2
        self.contact = tau*n**3*gram(S,weighted)
        self.local = tau*n**3*(gram(lap,weighted)-2*gram(B,B))

    def read(self,kernels,side):
        n = self.n
        a,b = (x.reshape(-1) for x in kernels)
        C0 = pi*n*(self.aa@a)
        C1 = pi/n*(self.aa@b)-4*pi*n*(self.bb@a)
        if side:
            C1 -= tau/side**3*np.eye(2)
        H = pi*n*(self.az@a)
        return dict(C0=C0,C1=C1,H=H,adjusted=H+self.orbital,
                    B=np.diag(C1+self.contact),D=np.diag(C0+self.local))


def gap(a,b):
    return max(l.peak(a[k]-b[k])/s.t.r.MASSES[0]/
               (1 if k in ("C1","B") else s.t.OMEGA**2) for k in a)
