"""Local and reciprocal couplings of equal-frequency canonical modes.

Complex amplitudes use (q + i p)/sqrt(2). Work in their common rotating frame.
"""
from math import cos, sin, pi
try:
    from numba import njit
except ImportError:
    def njit(f):
        return f


@njit
def stokes(x,y):
    cross = 2*x.conjugate()*y
    return abs(x)**2-abs(y)**2,cross.real,cross.imag


@njit
def profile(r):
    if abs(r)>=1.:
        return 0.,0.
    return cos(pi*r/2)**2,-pi/2*sin(pi*r)


@njit
def rotate(a,b,theta):
    # Flow of J = 2 Im(a* b).
    s,c = sin(theta),cos(theta)
    return c*a-s*b,s*a+c*b


@njit
def conditional(a,b,theta):
    # Flow of C = |a|^2 - |b|^2.
    z = complex(cos(theta),sin(theta))
    return z.conjugate()*a,z*b


@njit
def quadrature(a,b,theta):
    # Flow of S = 2 Re(a* b).
    s,c = sin(theta),cos(theta)
    return c*a-1j*s*b,c*b-1j*s*a


@njit
def generator(kind,i,j,z):
    """Coefficient of the pair potential. i is the carrier, j the receiver."""
    if kind==0:
        return (pi/9)*stokes(z[i,0],z[i,1])[0]*stokes(z[j,0],z[j,1])[2]
    if kind==1 or kind==2:
        k = 2*(kind-1)
        return (pi/6)*stokes(z[j,0],z[j,1])[kind-1]*stokes(z[i,k],z[i,k+1])[2]
    if kind==3:
        return (2./3)*abs(z[i,1])**2
    if kind==4:
        return (pi/2)*(stokes(z[j,0],z[i,0])[2]+stokes(z[j,1],z[i,1])[2])
    raise ValueError("unknown coupling")


@njit
def interact(kind,i,j,x,p,z,dt):
    """Exact Hamiltonian flow of a single position-dependent potential."""
    r = x[i]-x[j]
    if abs(r)>=1.:
        return
    w,grad = profile(r)
    impulse = dt*grad*generator(kind,i,j,z)
    p[i] -= impulse
    p[j] += impulse
    if kind==0:
        angle = dt*w*pi/9
        c = stokes(z[i,0],z[i,1])[0]
        spin = stokes(z[j,0],z[j,1])[2]
        z[j,0],z[j,1] = rotate(z[j,0],z[j,1],angle*c)
        z[i,0],z[i,1] = conditional(z[i,0],z[i,1],angle*spin)
    elif kind==1 or kind==2:
        k = 2*(kind-1)
        angle = dt*w*pi/6
        c = stokes(z[j,0],z[j,1])[kind-1]
        spin = stokes(z[i,k],z[i,k+1])[2]
        z[i,k],z[i,k+1] = rotate(z[i,k],z[i,k+1],angle*c)
        if kind==1:
            z[j,0],z[j,1] = conditional(z[j,0],z[j,1],angle*spin)
        else:
            z[j,0],z[j,1] = quadrature(z[j,0],z[j,1],angle*spin)
    elif kind==3:
        angle = dt*w*2/3
        z[i,1] *= complex(cos(angle),-sin(angle))
    else:
        for k in range(2):
            z[j,k],z[i,k] = rotate(z[j,k],z[i,k],dt*w*pi/2)


@njit
def advance(x,p,m,z,links,dt):
    """The graph fixes material species and lanes. No count or timing argument."""
    for i in range(len(x)):
        x[i] += .5*dt*p[i]/m[i]
    for n in range(len(links)):
        interact(links[n,0],links[n,1],links[n,2],x,p,z,.5*dt)
    for n in range(len(links)-1,-1,-1):
        interact(links[n,0],links[n,1],links[n,2],x,p,z,.5*dt)
    for i in range(len(x)):
        x[i] += .5*dt*p[i]/m[i]


@njit
def energy(x,p,m,z,links):
    value = 0.
    for i in range(len(x)):
        value += p[i]**2/(2*m[i])
        for k in range(4):
            value += abs(z[i,k])**2
    for n in range(len(links)):
        kind,i,j = links[n,0],links[n,1],links[n,2]
        r = x[i]-x[j]
        if abs(r)<1.:
            value += profile(r)[0]*generator(kind,i,j,z)
    return value
