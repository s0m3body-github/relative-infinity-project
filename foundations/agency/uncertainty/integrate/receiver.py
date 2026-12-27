"""Clocked local reversible observer and a separate, reciprocal output collision."""
from functools import lru_cache
from itertools import product
from math import cos,pi,sin
import numpy as np
from scipy.integrate import solve_ivp
from synthesis.consolidation.world.relational.observer import barrier

FIRST = 52
PERIOD = 64
WINDOW = 16
STRIKE = FIRST+3*PERIOD+24


def shuttle(local,hop=1):
    """Return a positive product as one. A carrier touches four parked pointers.

    Each entry in the history is a (tick, location, carrier) triple.
    Only the outward lane has controls. A separate presence rail travels too.
    """
    carrier = 1
    route = [(0,0,carrier)]
    for j,x in enumerate((1,2,3,4,3,2,1,0),1):
        if j<=4:
            carrier ^= int(local[x-1]<0)
        route.append((j*hop,x,carrier))
    return route


def bus(local,hop=1):
    a,b = (shuttle(channel,hop)[-1] for channel in local)
    return 2*(1-a[2])+1-b[2],a[0]


def update(a,b,x,y):
    # Three controlled NOTs into two fresh cells. Old controls survive.
    left = right = 0
    left ^= a & x
    right ^= b & x & y
    right ^= b & (1-x) & a
    return left,right


def latch(a,b):
    # Three toggles on the blank striker, including a Toffoli.
    return a ^ b ^ (a & b)


def walk(word,short=False,hop=1,damage=0,disturb=0):
    """word contains only the two actually delivered product bits per flight.

    The contact on the presence rail closes at the end of each slot.
    In a miss the new blank cells stay zero. All earlier cells remain
    isolated. The returned history is only used for verification.
    """
    a,b = 1,int(not short)
    trace = []
    for j,symbol in enumerate(word):
        x,y = 1-(symbol>>1),1-(symbol&1)
        x ^= (disturb>>(2*j))&1
        y ^= (disturb>>(2*j+1))&1
        arrives = FIRST+j*PERIOD+8*hop
        present = int(arrives<=FIRST+j*PERIOD+WINDOW)
        u,v = update(a,b,x,y)
        a,b = present*u,present*v
        if j+1<len(word):
            a ^= (damage>>(2*j))&1
            if not short:
                b ^= (damage>>(2*j+1))&1
        trace.append((arrives,present,a,b))
    return latch(a,b),trace


def classes():
    # Pairwise distinguishability at a common depth, no hidden step counter.
    return [len({tuple(walk(x+y)[0] for y in product(range(4),repeat=4-n))
                 for x in product(range(4),repeat=n)}) for n in range(5)]


def delayed(word,noise=0,destructive=False,hop=1):
    # Four one-hot controls for exactly one negative short result.
    # All wiring is fixed. Each active request chooses a long read using
    # stored short bits only. Noise flips a returned long sign.
    x = [1-(i>>1) for i in word]
    early = int(8*hop<=WINDOW)
    armed = 0
    for j in range(4):
        armed ^= int(all(x[h]^(h==j) for h in range(4)))
    live = early & armed
    read = []
    for j in range(4):
        enable = live & x[j]
        if enable:
            # One request to all four stations on the designated rack.
            # Earlier R letters need only be read in an enabled rack.
            read.append(j)
            positive = (1-(word[j]&1)) ^ ((noise>>j)&1)
            if destructive:
                positive = (noise>>j)&1
            live &= positive & int(8*hop+40<=PERIOD-1)
    return (early & int(all(x))) ^ live,read


@lru_cache(None)
def strike(flag,v,step):
    # Two equal unit masses. r = target position - striker position.
    # Energy comes from the incoming striker. The flag selects the
    # interaction height, never the final direction or target velocity.
    height = flag*2/3

    def rhs(t,state):
        a,b,x,y = state
        force = pi*height*sin(pi*(b-a))/2
        return x,y,-force,force

    def leave(t,state):
        return (state[1]-state[0])**2-1

    leave.terminal,leave.direction = True,1
    z = solve_ivp(rhs,(0,20),(-1.,0.,v,0.),events=leave,max_step=step,
                  method="DOP853",rtol=2e-12,atol=2e-14)
    if z.status!=1:
        raise ArithmeticError("no separation")
    a,b,x,y = z.y
    energy = (x*x+y*y)/2+height*np.cos(pi*(b-a)/2)**2
    exact = barrier.duration(v,4*height/v**2-1)
    err = max(abs(z.t[-1]-exact),max(abs(energy-v*v/2)),max(abs(x+y-v)),
              abs(y[-1]-v*int(height>v*v/4)))
    return dict(target=float(y[-1]),striker=float(x[-1]),time=float(z.t[-1]),
                energy=float(max(abs(energy-v*v/2))),momentum=float(max(abs(x+y-v))),
                margin=height-v*v/4,error=float(err))
