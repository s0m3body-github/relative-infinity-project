"""One use of a process between a launch and a return. Tensor order R, A, M, D."""
from math import cos,sin,pi,sqrt
from fractions import Fraction as F
from itertools import product
import numpy as np
from ..keeper.audit import couple,allowed,visit

I = np.eye(2)
X = I[::-1]
Z = np.diag([1.,-1.])
P = (I+1j*X)/sqrt(2)
BELL = I.ravel()/sqrt(2)
CONTROL = np.kron(I,np.kron((I+Z)/2,I)+np.kron((I-Z)/2,X))
TOUCH = np.kron(CONTROL,I)
COPY = np.kron(np.eye(4),CONTROL[:4,:4])


def gate(u):
    return np.kron(np.kron(I,u),np.eye(4))


def reduced(state,memory=False):
    a = state.reshape(4,4)
    return a.T@a.conj() if memory else a@a.conj().T


def distinguish(a,b):
    return float(sum(abs(np.linalg.eigvalsh(a-b)))/2)


def bell_return(state):
    return float(np.real(BELL@reduced(state)@BELL))


def check(theta):
    meter = np.array([cos(theta/2),sin(theta/2)])
    start = np.kron(np.kron(BELL,meter),I[0])
    def route(u):
        return TOUCH@gate(u)@TOUCH@start
    frozen,change = route(I),route(X)
    d = distinguish(reduced(frozen,True),reduced(change,True))
    left,right = route(P),route(P.conj())
    v = distinguish(reduced(left),reduced(right))
    back = gate(P.conj().T)
    unread = bell_return(back@left)
    reverse = TOUCH@back@TOUCH
    raw = bell_return(back@gate(P)@TOUCH@start)
    restored = float(abs(np.vdot(start,reverse@left))**2)
    protected = bell_return(reverse@COPY@left)
    basis = min(bell_return(frozen),bell_return(gate(X)@change))
    # No informed meter. A blind coin decides whether to conjugate the gate by Z.
    mismatch = 0.
    for phi in (0.,.07,.21,.65,pi/4,1.3,pi/2):
        u = cos(phi)*I+1j*sin(phi)*X
        p = (1+sin(theta))/2
        mixture = p*reduced(gate(u)@start)+(1-p)*reduced(gate(Z@u@Z)@start)
        mismatch = max(mismatch,float(np.max(abs(mixture-reduced(route(u))))))
    error = max(abs(d-cos(theta)),abs(v-sin(theta)),abs(d*d+v*v-1),
                abs(basis-1),abs(unread-(1+sin(theta))/2),abs(restored-1),
                abs(protected-.5),abs(raw-(1+sin(theta))/2),mismatch)
    return dict(knowledge=d,later=v,unread=unread,raw=raw,basis=basis,
                joint_reverse=restored,protected=protected,blind=mismatch,error=error)


def arbitrary(seed,bits,count):
    """No transparency required. Split all output systems between two observers."""
    rng = np.random.default_rng(seed)
    n = 2**bits
    worst = maximum = 0.
    for _ in range(count):
        def unitary():
            return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
        start = unitary()[:,0]
        end = unitary()
        a = end@start
        b = end@np.roll(start,n//2)
        for k in range(1,bits):
            def state(x,other):
                t = x.reshape(2**k,-1)
                return t@t.conj().T if other else t.T@t.conj()
            d = distinguish(state(a,False),state(b,False))
            v = distinguish(state((a+1j*b)/sqrt(2),True),state((a-1j*b)/sqrt(2),True))
            maximum = max(maximum,d*d+v*v)
            worst = max(worst,d*d+v*v-1)
    return dict(gap=worst,maximum=maximum,tests=(bits-1)*count)


def timing(outward,inward,deadline):
    return deadline >= outward+inward


def history(distance,hold):
    """Audit the earlier compensated actor after launch. Tags are removed at the end."""
    flags = []
    hits = 0
    v = F(2,5)
    low,high = allowed(v,v)
    scores = []
    for level in (low,(1+v*v)/2,high):
        mass = F(0)
        for (e,f),w in couple(v,v,level).items():
            for a,h,u,j,k in product((-1,1),repeat=5):
                pre = visit(a,j,h)
                latch = pre*j*(a*e)
                emitted = f*u
                # A blank carrier touches the source before flight, the visit after.
                meter = emitted
                final = visit(emitted,k,h*f*latch)
                meter *= final
                record = meter*k
                if record!=e*f:
                    flags.append("meter")
                if record>0:
                    mass += w/32
                hits += 1
        if mass!=level:
            flags.append("archive")
        scores.append(str(mass))
    ready = 2*distance+hold
    if timing(distance,distance+hold,ready-1) or not timing(distance,distance+hold,ready):
        flags.append("arrival")
    return dict(flags=flags,branches=hits,scores=scores,first=ready)
