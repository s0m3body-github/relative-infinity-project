"""Coefficient transport in z = g A^2 with the normalized free illumination held fixed."""
import numpy as np
from . import local, bridge


def mul(a,b):
    # Taylor coefficients, not raw derivatives.
    return np.stack((a[0]*b[0], a[0]*b[1]+a[1]*b[0],
                     a[0]*b[2]+a[1]*b[1]+a[2]*b[0]))


def shift(a):
    return np.stack((np.zeros_like(a[0]),a[0],a[1]))


def rotate(v,phi):
    # Expansion about +pi/2, valid because phi[0] is constant.
    z = np.stack((-np.ones_like(phi[0]),-1j*phi[1],-1j*phi[2]+.5*phi[1]**2))
    return np.stack((mul(z.conj(),v[:,1]),mul(z,v[:,0])),axis=1)


def bilinear(u,Bv):
    r = mul(u.conj(),Bv)
    response = -2*r.sum(axis=1).imag
    angular = 2*(r[:,0]-r[:,1]).real
    return response,angular


def overlap(u,v,phi):
    return bilinear(u,rotate(v,phi))


def evolve(n,b):
    x = np.arange(-24*n,24*n)/n
    centre = 25*n
    ops = local.Fourier(len(x),n)
    U,V,f,_,q,_ = local.prepare(x,"p0")
    c = bridge.coeff(8)[:,None]
    def series(v):
        return np.stack((v,np.zeros_like(v),np.zeros_like(v)))
    state = (series(c*U[:1]),series(c*V[:1]),series(f+np.pi/2),series(f),
             f,f,q/3,f,f,f,f,f)

    def rhs(y):
        u,v,phi,ell,F,pi,Q,s,H,h,C,d = y
        eu = mul(u.conj(),u).real
        ev = mul(v.conj(),v).real
        J = (eu[:,1]-ev[:,1])/3
        Bu,Bv = rotate(u,phi),rotate(v,phi)
        R,angular = bilinear(u,Bv)
        du = -ops.dx(u)-1j*v+1j*mul(ev.sum(axis=1,keepdims=True),u)+F**2*shift(Bv)
        dv = ops.dx(v)-1j*u+1j*mul(eu.sum(axis=1,keepdims=True),v)-F**2*shift(Bu)
        du[:,1] += 1j*mul(J,u[:,1])
        dv[:,1] -= 1j*mul(J,v[:,1])
        lap = np.fft.ifft(ops.d2*np.fft.fft(np.stack((F,H)))).real
        # The two signed branches have opposite R_2. Their common F_1 cancels.
        return (du,dv,b*ell,-F**2*shift(angular),
                pi,lap[0]-2.25*F-Q,s,-Q-F,
                h,lap[1]-2.25*H-C-4*F*R[2],d,-C-H)

    dt = 1/(2*n)
    samples = []
    for i in range(12*n+1):
        if i%(n//4)==0:
            samples.append([state[-2][centre],state[-1][centre]])
        if i==12*n:
            break
        rates = []
        temp = state
        for frac in (.5,.5,1.,0.):
            r = rhs(temp)
            rates.append(r)
            if frac:
                temp = tuple(a+dt*frac*z for a,z in zip(state,r))
        state = tuple(a+dt/6*(r+2*s+2*t+w) for a,r,s,t,w in zip(state,*rates))
    return np.array(samples).tolist()
