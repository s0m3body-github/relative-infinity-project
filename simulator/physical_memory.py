"""Relativistic receiving face, local proof mass and oscillator energy reader.

State order is q, p, face rapidity, extension, proof mass rapidity, z, z',
proper time, lab incident, returned and transmitted energy. Inactive channels
are either zero or, for m=0, unloaded diagnostics. All rest energies in M=1.
"""
from math import cosh, exp, sinh, tanh, pi

try:
    from numba import njit
except ImportError:
    def njit(f):
        return f

OMEGA = 2*pi/384


@njit
def face(y,m,beta):
    q,p,_,x,_,z,v = y[:7]
    b = exp(-beta*z)
    u = b*(abs(q)**2+abs(p)**2)/2
    mode = (v*v+(OMEGA*z)**2)/2
    strain = m*(OMEGA*x)**2/2
    return 1-m+u+strain+mode,b,u,mode,strain


@njit
def rate(y,f,h0,lam,m,beta):
    """Design parameter derivative. h0=0 means free proper-time evolution."""
    q,p,eta,x,xi,z,v = y[:7]
    mass,b,u,_,_ = face(y,m,beta)
    h = exp(eta)
    d = h/h0 if h0 else 1.
    a = f/h
    c = lam*b*p/2
    recoil = -2*(c.conjugate()*a).real
    spring = OMEGA**2*x
    return (d*b*p, -d*(b*q+lam*(a+c)), d*(recoil+m*spring)/mass,
            d*tanh(xi-eta), -d*spring/cosh(xi-eta), d*v, d*(beta*u-OMEGA**2*z), d,
            d*h*abs(a)**2, d*abs(c)**2/h, d*h*abs(a+c)**2)


@njit
def totals(y,m,beta):
    mass,b,u,mode,strain = face(y,m,beta)
    eta,xi = y[2],y[4]
    k,r,w = y[8:]
    kinetic = 2*(mass*sinh(eta/2)**2+m*sinh(xi/2)**2)
    momentum = mass*sinh(eta)+m*sinh(xi)
    # The invariant excess includes relative motion, not translation of the pair.
    rest = u+mode+strain
    d2 = rest*(2+rest)+4*m*mass*sinh((xi-eta)/2)**2
    delta = d2/(1+(1+d2)**.5)
    return (rest+kinetic+r+w-k,momentum+w-r-k,delta,momentum,
            rest+kinetic,u,mode,strain)


@njit
def add(y,k,h):
    return (y[0]+h*k[0],y[1]+h*k[1],y[2]+h*k[2],y[3]+h*k[3],y[4]+h*k[4],
            y[5]+h*k[5],y[6]+h*k[6],y[7]+h*k[7],y[8]+h*k[8],y[9]+h*k[9],y[10]+h*k[10])


@njit
def step(y,dt,a,b,c,lam,m,beta):
    k1 = rate(y,a[0],a[1],lam,m,beta)
    k2 = rate(add(y,k1,dt/2),b[0],b[1],lam,m,beta)
    k3 = rate(add(y,k2,dt/2),b[0],b[1],lam,m,beta)
    k4 = rate(add(y,k3,dt),c[0],c[1],lam,m,beta)
    z = add(add(add(add(y,k1,dt/6),k2,dt/3),k3,dt/3),k4,dt/6)
    # One addition for the clock. The last ulp cannot be split into RK stages.
    clock = y[7]+(dt if a[1]==0. else dt*(k1[7]+2*k2[7]+2*k3[7]+k4[7])/6)
    return z[:7]+(clock,)+z[8:]
