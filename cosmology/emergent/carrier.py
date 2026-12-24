"""An autonomous local field coupled reciprocally to two recurring profiles."""
from dataclasses import dataclass
from math import cos,sin,pi
import os
os.environ.setdefault("NUMBA_NUM_THREADS","1")
import numpy as np
from numba import njit
from synthesis.consolidation.returns.pattern import motion

LENGTH = 48
OMEGA = pi/192
SPEED = .5
ANGLES = {"base":(.60,.85),"broad":(.35,.60),"hidden":(pi/6,.85)}
MESH = (24,48,96)


@dataclass
class State:
    n: int
    kappa: float
    eta: float
    x: np.ndarray
    z: np.ndarray
    phi: np.ndarray
    pi: np.ndarray


def profile(x,amount,mass,g,speed=1.):
    """The amount argument is Q/4. The shape angle is generally different."""
    if min(mass,g,speed)<=0:
        raise ValueError("outside positive branch")
    a = amount*g/speed
    return np.sqrt(mass/g)*motion.profile(x*mass/speed,a,0.,0.)


def initial(n,pair,mode,eta,load):
    x = np.arange(-LENGTH*n//2,LENGTH*n//2)/n
    if mode=="gradient":
        phi = -.1*np.cos(2*pi*x/LENGTH)
    else:
        phi = np.full_like(x,{"fixed":0.,"rest":0.,"low":-.1,"high":.1}[mode])
    p0 = float(phi[len(x)//2])
    z = np.stack([profile(x,a,1+p0,1+eta*p0) for a in ANGLES[pair]])
    if (mode=="fixed") != (load==0.) or load<0:
        raise ValueError("zero susceptibility is a frozen control only")
    return State(n,load*OMEGA**2,eta,x,z,phi,np.zeros_like(x))


def charge(s):
    return np.sum(abs(s.z)**2,axis=(1,2))/s.n


@njit(inline="always")
def phase(u,v,k):
    r = u.real*u.real+u.imag*u.imag
    l = v.real*v.real+v.imag*v.imag
    return u*complex(cos(k*l),sin(k*l)),v*complex(cos(k*r),sin(k*r)),r*l


@njit(inline="always")
def change(u,v,c,y):
    return c*u+y*v,c*v+y*u,2*(u.real*v.real+u.imag*v.imag)


@njit
def kernel(z,f,p,n,kap,eta,count):
    # pi in State is d phi/dt. Canonical field momentum is pi/kappa.
    direction = 1 if count>0 else -1
    h = direction/n
    b = .5*h
    cells = len(f)
    tmp = np.empty_like(z)
    for _ in range(abs(count)):
        for i in range(cells):
            j = (i+direction)%cells
            k = (i-direction)%cells
            a = b*(1+f[i])
            c,y = cos(a),complex(0.,-sin(a))
            force = SPEED**2*n*n*(f[j]+f[k]-2*f[i])-OMEGA**2*f[i]
            for w in range(2):
                u,v,rl = phase(z[w,0,i],z[w,1,i],b*(1+eta*f[i]))
                u,v,mix = change(u,v,c,y)
                force += kap*(eta*rl-mix)
                tmp[w,0,j],tmp[w,1,k] = u,v
            p[i] += b*force
        for i in range(cells):
            f[i] += h*p[i]
        for i in range(cells):
            j = (i+1)%cells
            k = (i-1)%cells
            a = b*(1+f[i])
            c,y = cos(a),complex(0.,-sin(a))
            force = SPEED**2*n*n*(f[j]+f[k]-2*f[i])-OMEGA**2*f[i]
            for w in range(2):
                u,v,mix = change(tmp[w,0,i],tmp[w,1,i],c,y)
                u,v,rl = phase(u,v,b*(1+eta*f[i]))
                force += kap*(eta*rl-mix)
                z[w,0,i],z[w,1,i] = u,v
            p[i] += b*force


def advance(s,count):
    kernel(s.z,s.phi,s.pi,s.n,s.kappa,s.eta,count)


def energy(s):
    h = 1/s.n
    matter = sum(float(motion.fields(w,h,0.,1+s.phi,1+s.eta*s.phi)["E"].sum()*h)
                 for w in s.z)
    if not s.kappa:
        return matter,0.,0.
    gradient = s.n*(np.roll(s.phi,-1)-s.phi)
    plus = s.pi**2+SPEED**2*gradient**2
    potential = OMEGA**2*s.phi**2
    return (matter,float((plus+potential).sum()*h/(2*s.kappa)),
            float((plus-potential).mean()/(2*s.kappa)))


def receiver(t,phase,distance):
    """Test-light transport at one site per step between repeated stations."""
    ticks = phase/(2*pi)
    if np.min(np.diff(ticks,axis=1))<=0:
        raise ValueError("nonmonotone clock")
    f = np.gradient(ticks,t,axis=1,edge_order=2)
    if np.min(f)<=0:
        raise ValueError("lost carrier")
    def time(tick):
        if not 0<=tick<=ticks[0,-1]:
            raise ValueError("missing emission")
        return float(np.interp(tick,ticks[0],t))
    def read(w,at):
        if at>t[-1]+1.e-10:
            raise ValueError("missing reception")
        return float(np.interp(at,t,w))
    def event(n):
        send,stop = time(n),time(n+1)
        mid = time(n+.5)
        signal = read(ticks[0],stop+distance)-read(ticks[0],send+distance)
        line = read(f[0],mid+distance)/read(f[0],mid)
        radar = (read(ticks[0],send+2*distance)-n)/2
        return dict(tick=n,line=line,interval=signal,radar=radar)
    last = int(read(ticks[0],t[-1]-2*distance))
    if last<8:
        raise ValueError("short record")
    first = [event(i) for i in (0,2,4)]
    late = [event(i) for i in (last-4,last-2,last)]
    dist = np.array([e["radar"] for e in first+late])
    def curvature(y):
        return float((y[2]-2*y[1]+y[0])/(4*y[1]))
    def ratio(i):
        lo,hi = time(i),time(i+1)
        return read(ticks[1],hi)-read(ticks[1],lo)
    rel0 = ratio(0)
    rel = [ratio(i)/rel0-1 for i in range(int(ticks[0,-1]))]
    return dict(first=first,last=late,curvature=curvature(dist[:3]),
                late_curvature=curvature(dist[-3:]),relative=max(rel,key=abs),
                relative_series=rel,ratio0=rel0)
