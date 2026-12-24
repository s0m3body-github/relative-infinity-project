"""Forward method of steps. Complex positions and velocities in the orbital plane."""
from collections import deque
from cmath import exp
from math import sqrt, tau


def scalar(a,b):
    return (a.conjugate()*b).real


def cross(a,b):
    return (a.conjugate()*b).imag


def source(r,v):
    # Explicit fifth derivative of the planar STF moment on the Newtonian RHS.
    # Return the two planar components as one complex number, and q_z / sqrt(3).
    d = scalar(r,r)
    u = 1/(d*sqrt(d))
    h,w = scalar(r,v)/d,scalar(v,v)/d
    a = u*h*(105*h*h-45*w)
    b = u*(24*w-8*u-120*h*h)
    c = 30*u*h
    return (a*r+b*v)*r+c*v*v,(a+b*h+c*w)*d/3


def read(history,s):
    # Cubic Lagrange interpolation through the last four available source cuts.
    w = (-s*(s-1)*(s-2)/6, (s+1)*(s-1)*(s-2)/2,
         -(s+1)*s*(s-2)/2, (s+1)*s*(s-1)/6)
    x = y = 0.
    for j,k in enumerate(w):
        p,q = history[j]
        x += k*p
        y += k*q
    return x,y


def step(r,v,x,y,h,slope,left=None,mid=None,right=None):
    a,b = slope(r,v,x,y,left)
    v1,y1 = v+h*a/2,y+h*b/2
    c,d = slope(r+h*v/2,v1,x+h*y/2,y1,mid)
    v2,y2 = v+h*c/2,y+h*d/2
    f,g = slope(r+h*v1/2,v2,x+h*y1/2,y2,mid)
    v3,y3 = v+h*f,y+h*g
    i,j = slope(r+h*v2,v3,x+h*y2,y3,right)
    return (r+(v+2*v1+2*v2+v3)*(h/6),v+(a+2*c+2*f+i)*(h/6),
            x+(y+2*y1+2*y2+y3)*(h/6),y+(b+2*d+2*g+j)*(h/6))


def gravity(r,v,x,y,old):
    return -r/abs(r)**3,0.


def elements(r,v,x,y,variation):
    d = abs(r)
    j = cross(r,v)
    if variation:
        momentum = cross(x,v)+cross(r,y)
        ev = -1j*(momentum*v+j*y)-x/d+r*(scalar(r,x)/d**3)
        energy = scalar(v,y)+scalar(r,x)/d**3
    else:
        momentum = j
        ev = -1j*v*j-r/d
        energy = scalar(v,v)/2-1/d
    return dict(energy=energy,angular=momentum,ex=ev.real,ey=ev.imag)


def advance(e,lag,kind,cells,strength=None,trace=None):
    """Integrate either the first variation at zero or a signed finite trial."""
    if not (0<=e<1 and 0<lag<1 and cells>=2 and kind in ("direct","inertial","stored")):
        raise ValueError("invalid input for resolved crossing")
    h = lag/cells
    r0,v0 = complex(1-e),1j*sqrt((1+e)/(1-e))
    variation = strength is None
    rotation = exp(2j*lag) if kind=="stored" else 1.
    # Independent initialization of the incoming history by an unforced
    # backward integration. The interaction starts at t=0 in finite trials.
    r,v = r0,v0
    history = deque([source(r,v)],maxlen=cells+2)
    for _ in range(cells+1):
        r,v,_,_ = step(r,v,0.,0.,-h,gravity)
        history.appendleft(source(r,v))
    r,v,x,y = r0,v0,0j,0j

    def slope(r,v,x,y,old):
        a,b = source(r,v)
        if kind!="direct":
            a = (a+rotation*old[0])/2
            b = (b+old[1])/2
        recoil = -a*r.conjugate()-b*r
        inv = 1/abs(r)**3
        if variation:
            return -inv*r,inv*(3*r*scalar(r,x)/scalar(r,r)-x)+recoil
        return -inv*r+strength*recoil,0.

    next_sample = 1
    for i in range(int(tau/h)+1):
        dt = min(h,tau-i*h)
        if dt<=0:
            break
        left = history[1]
        mid = read(history,dt/(2*h))
        right = history[2] if dt==h else read(history,dt/h)
        r,v,x,y = step(r,v,x,y,dt,slope,left,mid,right)
        history.append(source(r,v))
        if trace is not None and (i*h+dt)>=next_sample*tau/8:
            trace.append(dict(time=i*h+dt,**elements(r,v,x,y,variation)))
            next_sample += 1
    result = elements(r,v,x,y,variation)
    if variation:
        result.update(position_error=abs(r-r0),velocity_error=abs(v-v0))
    return result
