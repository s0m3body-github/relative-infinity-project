"""Motion before first contact. The two local registers can arrive in either order."""
from dataclasses import dataclass
from math import isfinite, pi

import numpy as np

from ...crossing import E0
from ...spectrum import TURN
from ..veto.gate import Latch, Meter, deliver, fire, project

H=1/16
FLIP=np.repeat((-1.)**np.arange(1,9),2)


@dataclass(frozen=True)
class Path:
    """Lengths divided by nominal speed. Bias is fractional frequency error."""
    back: float=0.
    lead: float=0.
    speed: float=1.
    bias: float=0.
    relative: float=0.

    def __post_init__(self):
        if (min(self.back,self.lead)<0 or self.speed<=0 or self.bias<=-1 or
                not all(map(isfinite,(self.back,self.lead,self.speed,self.bias,self.relative)))):
            raise ValueError("unphysical path")

    @property
    def wait(self):
        return self.back/(1+self.bias)+self.lead/self.speed

    @property
    def offset(self):
        return self.relative*self.wait/TURN

    @property
    def reach(self):
        return self.speed*self.back/(pi*(1+self.bias))+self.lead

    @property
    def energy(self):
        return E0*(self.speed**2+self.relative**2)/2


def return_check(path,n):
    """Integrate until the first return. Locate the turning point and exit within steps."""
    if path.back<=0 or n<16:
        raise ValueError("no resolved spring")
    k=(pi*(1+path.bias)/path.back)**2

    def advance(q,v,step):
        # Taylor polynomial of RK4 for the constant harmonic generator.
        a=step*step*k
        c=1-a/2+a*a/24
        s=step*(1-a/6)
        return c*q+s*v,c*v-k*s*q

    def event(q,v,channel):
        lo,hi=0.,dt
        for _ in range(50):
            mid=(lo+hi)/2
            if advance(q,v,mid)[channel]<0:
                lo=mid
            else:
                hi=mid
        return hi,advance(q,v,hi)

    dt=path.back/(n+.37)
    q,v=0.,-path.speed
    reach=None
    for i in range(2*n):
        x,u=advance(q,v,dt)
        if v<0<=u:
            reach=-event(q,v,1)[1][0]
        if q<0<=x and reach is not None:
            duration,(_,speed)=event(q,v,0)
            return i*dt+duration,speed,reach
        q,v=x,u
    raise ValueError("no return in control interval")


@dataclass(frozen=True)
class Port:
    contact: str
    path: Path


def plans(stress):
    cfg={}
    for speed in (99,100,101):
        v=speed/100
        for kind in ("single","copies","shaped","straight","return","tail","fold","bare"):
            ports=[]
            for side in (-1,1):
                name="full"
                delay=TURN+side*H
                path=Path(speed=v)
                if kind=="single":
                    name="single"
                if kind=="shaped":
                    name="early" if side<0 else "late"
                if kind=="straight":
                    path=Path(lead=delay,speed=v)
                if kind=="return":
                    path=Path(delay,speed=v)
                if kind=="tail":
                    path=Path(TURN-H,(side+1)*H,v)
                if kind in ("fold","bare"):
                    path=Path(TURN/2+side*H,speed=v)
                    if kind=="fold":
                        name="fold"
                ports.append(Port(name,path))
            cfg[kind+str(speed)]=tuple(ports[:1] if kind=="single" else ports)
    for k,i in (("together",0),("cancel",1),("reverse",-1)):
        cfg[k]=(Port("early",Path(TURN-i*H)),Port("late",Path(TURN+i*H)))
    if stress:
        for i in (-1,1):
            b=.01*i
            r=.0001*i
            for key,first,second in (
                ("small",Path(TURN-H,bias=b/10),Path(TURN+H,bias=b/10)),
                ("common",Path(TURN-H,bias=b),Path(TURN+H,bias=b)),
                ("opposite",Path(TURN-H,bias=b),Path(TURN+H,bias=-b)),
                ("one",Path(TURN-H,bias=b),Path(TURN+H)),
                ("mixed",Path(TURN-H,speed=1+b),Path(TURN+H,speed=1-b)),
                ("side",Path(TURN-H,relative=r),Path(TURN+H,relative=r)),
                ("side_one",Path(TURN-H,relative=r),Path(TURN+H)),
                ("side_opposite",Path(TURN-H,relative=r),Path(TURN+H,relative=-r))):
                cfg[key+str(i)]=(Port("full",first),Port("full",second))
            cfg["short_error"+str(i)]=tuple(
                Port("fold",Path(TURN/2+j*H,bias=b)) for j in (-1,1))
    return cfg


def settle(a,b,ta,tb,opposed):
    """Sort deliveries in the world. The gate only sees the occupied slots and marks."""
    first=int(tb<ta)
    words=(Meter(round(a)),Meter(round(b)))
    state=deliver(Latch(),first,words[first])
    if project(fire(state,opposed)) is not None:
        raise ValueError("answer before second mark")
    state=deliver(state,1-first,words[1-first])
    return project(fire(state,opposed))
