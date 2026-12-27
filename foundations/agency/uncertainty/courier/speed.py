"""Exhaust both infinite velocity tails by complete sweeps between meetings."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import floor, lcm
import numpy as np
from . import ballistic as b

EDGES,TIMES = b.h.route()
L = lcm(*(t.denominator for t in TIMES))
BOUNDARIES = tuple(sorted({F(0),F(1),*TIMES}))
SIZE = 4**5


def orders():
    return permutations(range(4))


def identity():
    return np.arange(2*SIZE,dtype=np.int16)


@lru_cache(None)
def hit(i,j):
    # Major digit is body 0. Bit ten is the sign.
    index = identity()
    x,y = 4**(4-i),4**(4-j)
    out = index.copy()
    for a,c in enumerate(b.AXES):
        for d,e in enumerate(b.AXES):
            phase,left,right = b.passage.pair(c,e)
            mask = (index//x%4==a)&(index//y%4==d)
            out[mask] += (b.AXES.index(left)-a)*x+(b.AXES.index(right)-d)*y
            if phase<0:
                out[mask] ^= SIZE
    if not np.array_equal(np.sort(out),index):
        raise ValueError("gate lost a sign or letter")
    return out


def gate_seq(order):
    z = identity()
    for i in order:
        z = hit(i,4)[z]
    return z


@lru_cache(None)
def sweeps(order):
    move = gate_seq(order)
    powers = [identity()]
    current = move
    while not np.array_equal(powers[0],current):
        powers.append(current)
        current = move[current]
    return np.stack(powers)


M = len(sweeps(tuple(range(4))))


def direct(v,x):
    state = identity()
    for edge in b.grid(v,x):
        state = hit(*edge)[state]
    return state


@lru_cache(None)
def end_map(t,tail):
    z = gate_seq(tail)
    for edge,at in zip(EDGES,TIMES):
        if at==t:
            z = hit(*edge)[z]
    return z


def sector(v,x):
    """Signed one-lap maps at v+d*k*L, k=0..M-1, for an exterior speed."""
    if 1<=v<=5:
        raise ValueError("not a speed tail")
    d = 1 if v>5 else -1
    state = identity()[None,:]
    ks = np.arange(M)
    for t,u in zip(BOUNDARIES,BOUNDARIES[1:]):
        gaps = [(d*(pos-x+(speed-v)*t))%1 for pos,speed in zip(b.X,b.V)]
        if min(gaps)==0:
            # Crossing one unrelated original exactly at another pair's
            # meeting is allowed. Assign it to the preceding interval.
            gaps = [g or F(1) for g in gaps]
        order = tuple(sorted(range(4),key=lambda i:(gaps[i],d*b.V[i])))
        count = sum(1+floor(d*(v-speed)*(u-t)-g) for speed,g in zip(b.V,gaps))
        n,r = divmod(count,4)
        indices = (n+int((u-t)*L)*ks)%M
        state = sweeps(order)[indices[:,None],state]
        state = end_map(u,order[:r])[state]
    return state


def witness(v,x,meter):
    return b.metrics(b.frames(b.route(v,x),meter[1]),1 if meter[0]=="+" else -1)


def marked(tables):
    """Retain the two input-sign terms, with either meter polarity."""
    rows = np.arange(len(tables))[:,None]
    state = np.array([256,257,258,259])[None,:]
    history = []
    for _ in range(12):
        state = tables[rows,state]
        history.append(state)
    data = np.stack(history,axis=1)
    visible = ((data%SIZE>0)&(data%SIZE<=3))
    early = visible[:,:10,:].any(axis=1)
    late = visible[:,11,:]
    for symbol in ("+I","+X","-X","+Y","-Y","+Z","-Z"):
        m = b.AXES.index(symbol[1])
        phase = SIZE if symbol[0]=="-" else 0
        home = (data[:,11,0]==256)|(data[:,11,m]==256+phase)
        first = (data[:,10,0]==64)|(data[:,10,m]==64+phase)
        seen = early[:,0]|early[:,m]
        copy = home&(late[:,0]|late[:,m])
        yield symbol,dict(both=seen&home,strong=seen&home&first,copy=copy,triple=copy&first)
