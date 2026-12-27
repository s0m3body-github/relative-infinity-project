"""Physical supports on consecutive triples, directed parity signals and mechanical scoring."""
from functools import lru_cache
from itertools import product
from math import sqrt
import numpy as np
from ..integrate import meter
from ..circulation import game, target
from . import pair


def supports():
    """Order the L, seven short and 82 long-only sites, using P and Q as local Z and X."""
    p,q,_ = meter.products()
    sites = sorted(p)+sorted(set(q)-set(p))
    assert len(p)==8 and len(q)==len(sites)==90 and sites[0]==(0,0)
    assert all(p[k]!=q[k] for k in p)
    return sites


def hardware(j):
    # Derive the pointers for three consecutive outputs with a previous boundary.
    # X and Z bitsets are in the calibrated local bases. Test every input column
    # of each elementary meter and every single-letter Pauli disturbance.
    site = supports()[j]
    bit = lambda t,i: 1<<(90*t+i)
    def row(t,a,b):
        return sum(bit(t,i) for i in range(a,b))
    def pull(x,z):
        # Pull a readout back through the seven CNOTs on each trip.
        for t in range(4):
            for i in range(7,0,-1):
                if x&bit(t,i):
                    x ^= bit(t,0)
                if z&bit(t,0):
                    z ^= bit(t,i)
        return x,z
    # After the trip the helper meters read Z1 X2 and X1 Z2, X on each
    # boundary. The 82 long factors need only one local X per flight.
    wires = [(bit(1,0),bit(0,0)|bit(2,0)),(bit(2,0),bit(1,0)|bit(3,0)),
             (row(0,1,90)|row(2,1,90),row(1,1,8)),(row(1,1,90)|row(3,1,90),row(2,1,8))]
    expected = [(bit(1,0),row(0,0,8)|row(2,0,8)),(bit(2,0),row(1,0,8)|row(3,0,8)),
                (row(0,0,90)|row(2,0,90),row(1,1,8)),(row(1,0,90)|row(3,0,90),row(2,1,8))]
    actual = [pull(*p) for p in wires]
    assert actual==expected
    # At a helper H on each physical spin, CZ then H diagonalize both
    # commuting products, with the two Z results on the right output slots.
    h = np.kron(pair.H,pair.H)
    z = np.kron(game.Z,game.I)
    x = np.kron(game.I,game.X)
    unitary = h@pair.CZ@h
    truth = z@x
    swap = np.eye(4)[[0,2,1,3]]
    err = max(np.linalg.norm(unitary.T@z@unitary-truth),
              np.linalg.norm(unitary.T@swap@z@swap@unitary-swap@truth@swap))
    masks = []
    for t,(x,z) in product(range(4),((1,0),(0,1),(1,1))):
        loc = bit(t,j)
        check = sum(1<<k for k,(a,b) in enumerate(actual) if (x*b^z*a)&loc)
        masks.append(check)
    return dict(flags=[] if err<1e-11 else ["meter"],site=site,error=err,masks=masks)


def paths(hop,direct,extra=0,broken=False):
    # Terminal outputs at (-192,-128,-64,0). Distinct one-bit lanes can XOR
    # coincident flags. Route each local meter outcome to its actual destination.
    arrives,seen = [],[]
    for k,end in enumerate((-32,32)):
        times = []
        # The seven helpers read two local products, both available after
        # the second outbound sweep and one tick for their local meter.
        signals = [(i,-64+i*hop+1) for i in range(1,8)]
        signals.extend((i,(-192+64*t)+(i*hop if i<8 else 0))
                       for t in (k,k+2) for i in range(1 if t in (0,3) else 8,90))
        for site,ready in signals:
            distance = abs(site-end) if direct else site+abs(end)
            times.append(ready+distance*hop+extra)
        arrives.append(max(times))
        seen.append(max(times)<=100 and not (k==1 and broken))
    return arrives,seen


@lru_cache(None)
def hit(flag,speed):
    return int(target.receiver.strike(flag,speed,.04)["target"]>.5)


def run(hop,direct,lam,c,flip,extra=0,speed=1.,broken=False):
    times,reach = paths(hop,direct,extra,broken)
    # Interior triple. Both ends use 82 earlier factors from two different
    # flights. Independent pointer flips. A missing factor disables that fix.
    even = 1.
    for _ in range(164):
        even = even*(1-flip)+(1-even)*flip
    current = [c*(2*even-1) if flag else lam for flag in reach]
    rho = pair.expected(*current)
    score,table,err = game.pointer(rho)
    # Apply rail deadlines and the reciprocal scorer to every answer.
    enabled = 14*hop<=30 and 30+32*hop<=100
    arrived = 101+32*hop<=208
    mass = 0.
    for x,y,a,b in product(range(2),repeat=4):
        passed = arrived and (((enabled&a)^(enabled&b))==x*y)
        mass += hit(int(passed),speed)*table[x,y,a,b]/4
    analytic = [c*(1-2*flip)**164 if ok else lam for ok in reach]
    forecast = .5+sum(analytic)/2**2.5 if enabled else .75
    if not arrived or speed**2/4>=2/3:
        forecast = 0.
    err = max(err,abs(float(mass)-forecast))
    return dict(flags=[] if err<1e-10 else ["target"],hop=hop,direct=direct,reach=reach,
                times=times,lam=lam,c=c,flip=flip,extra=extra,speed=speed,broken=broken,
                enabled=enabled,motion=float(mass),error=float(err))
