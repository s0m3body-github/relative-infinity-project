"""Separately prepare a local post-read state for each second use or probe."""
from itertools import product
from math import cos,sin,pi,sqrt
import numpy as np
from .spin import Z,X,I,PHI,mean


def extremes(m):
    return product(tuple(product(range(2),repeat=2)),repeat=m)


def available(flags):
    stationary = sum((a,a) in flags for a in range(2))
    changes = sum((a,1-a) in flags for a in range(2))
    return .5-.25*stationary,.5+.25*changes


def envelope(c,e):
    c = max(-1.,min(1.,c))
    u = max(-1.,min(1.,1-2*e))
    r = sqrt((1-u*u)*(1-c*c))
    return (1-c*u-r)/2,(1-c*u+r)/2


def probe(ops,sigma):
    """Ancilla starts in +. Control the product, then measure its X sign."""
    n = len(sigma)
    control = np.eye(2*n)
    control[n:,n:] = ops[0]@ops[1]
    incoming = np.kron(np.ones((2,2))/2,sigma)
    state = control@incoming@control.T
    return float(np.trace(state@np.kron(X,np.eye(n))))


def measure(ops,prepare):
    n = len(ops[0])
    eye = np.eye(n)
    psi = np.pad(PHI,(0,2*n-4))
    bob = ((Z+X)/sqrt(2),(Z-X)/sqrt(2))
    score = sum((-1)**(x*y)*mean(np.kron(a,b),psi)
                for x,a in enumerate(ops) for y,b in enumerate(bob))
    out = np.zeros((n,n))
    repeat = change = 0.
    error = 0.
    for x,op in enumerate(ops):
        for bit,sgn in enumerate((1,-1)):
            P = (eye+sgn*op)/2
            sigma = prepare(x,bit,P)
            error = max(error,abs(float(np.trace(sigma))-1),-float(np.linalg.eigvalsh(sigma)[0]))
            # Independent verification of all first-record probabilities by
            # conditional local preparation and projection on the other spin.
            R = P[:2,:2].T/2
            for b in bob:
                for s in (1,-1):
                    Q = (I+s*b)/2
                    after = np.trace(np.kron(sigma,R)@np.kron(eye,Q))
                    error = max(error,abs(float(after)-mean(np.kron(P,Q),psi)))
            out += sigma/4
            repeat += float(np.trace(sigma@(eye-P)))/4
            change += float(np.trace(sigma@(eye-sgn*ops[1-x])))/8
    c = probe(ops,out)
    lo,hi = envelope(c,repeat)
    return dict(repeat=repeat,change=change,probe=c,score=score,
                error=max(error,lo-change,change-hi),edge=min(abs(change-lo),abs(change-hi)))


def flag_trial(flags,target):
    n = len(flags)+2
    ops = []
    for x,pauli in enumerate((Z,X)):
        a = np.eye(n)
        a[:2,:2] = pauli
        for k,f in enumerate(flags):
            a[k+2,k+2] = 1-2*f[x]
        ops.append(a)
    def write(x,bit,P):
        state = np.zeros_like(P)
        for k,f in enumerate(flags):
            if f[x]==bit and f[1-x]==bit^target:
                state[k+2,k+2] = 1
                return state
        state[:2,:2] = P[:2,:2]
        return state
    return measure(ops,write)


def allocation(i,total):
    worst = 0.
    counts = [0]*5
    support = [0]*5
    for m in range(5):
        for flags in list(extremes(m))[i::total]:
            counts[m] += 1
            targets = available(flags)
            support[m] += targets==(0,1)
            for bit in (0,1):
                row = flag_trial(flags,bit)
                worst = max(worst,row["error"],abs(row["score"]-sqrt(8)),abs(row["repeat"]),
                            abs(row["change"]-targets[bit]),abs(row["probe"]-1+2*targets[bit]))
    return dict(flags=[] if worst<1e-12 else ["spare"],counts=counts,support=support,error=worst)


def sequence(i):
    theta = pi*i/16
    ops = (Z,cos(theta)*Z+sin(theta)*X)
    worst = 0.
    examples = []
    for j in range(65):
        angle = j*pi/32
        def tilt(x,bit,P):
            a = theta*x+(1-2*x)*angle
            return (I+(1-2*bit)*(cos(a)*Z+sin(a)*X))/2
        row = measure(ops,tilt)
        worst = max(worst,row["error"],row["edge"],abs(row["probe"]-cos(theta)),
                    abs(row["repeat"]-(1-cos(angle))/2),
                    abs(row["change"]-(1-cos(theta-angle))/2))
        if i==8 and j in (0,8,16,48):
            examples.append(row)
    control = measure(ops,lambda x,b,P:I/2)
    worst = max(worst,abs(control["repeat"]-.5),abs(control["change"]-.5))
    return dict(flags=[] if worst<1e-7 else ["tilt"],error=worst,examples=examples)
