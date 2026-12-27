"""The probability of anticipating all returned X signs at fixed reference loss."""
from fractions import Fraction as F
from math import comb, sqrt
from functools import lru_cache
import numpy as np
from . import meter as m
from quantum.energy_exchange.assembly.memory.transfer import channel as q


def weight(k,rule):
    return k if rule=="sum" else int(k>0)


def pair(n,rule,a):
    # Exact evaluation of both the constructed experiment and its dual bound.
    rows = [(comb(n,k),weight(k,rule)) for k in range(n+1)]
    norm = sum(num/(a+w)**2 for num,w in rows)
    d = sum(num*w/(a+w)**2 for num,w in rows)/norm
    gain = sum(num/(a+w) for num,w in rows)
    p = gain**2/(2**n*norm)
    if p!=(a+d)*gain/(2**n):
        raise ArithmeticError
    return d,p


def threshold(n,rule):
    lo,hi = F(0),F(1)
    target = F(1,100)
    if 2**n<=100 or pair(n,rule,hi)[1]<=target:
        raise ValueError("outside bracket")
    for _ in range(72):
        mid = (lo+hi)/2
        if pair(n,rule,mid)[1]<target:
            lo = mid
        else:
            hi = mid
    return pair(n,rule,lo),pair(n,rule,hi)


@lru_cache(None)
def branches():
    off = m.travel(12)
    on = m.branch([(1,3,"X"),(3,3,"X"),(4,3,"Y")])
    calibrated = on*np.conj(m.phase(off.conj().T@on,"X"))
    return (off,calibrated)


def realize(n,rule,a):
    """Contract independent spin worlds conditional on a possibly entangled probe word."""
    size = 1<<n
    values = np.array([float(1/(a+weight(i.bit_count(),rule))) for i in range(size)])
    values /= np.linalg.norm(values)
    # Matrix of the success event in the two possible controls on one ring.
    init = m.spin.prepare()
    match = np.zeros((2,2),complex)
    miss = []
    for i,left in enumerate(branches()):
        y = m.spin.propagate(left,init)
        miss.append(1-m.spin.record(y)["overlap"])
        for j,right in enumerate(branches()):
            op = m.matrix(0,"X") if i!=j else m.EYE
            match[j,i] = np.trace(op@left@init@right.conj().T)/2
    measured = float((values@q.tensor(*([match]*n))@values).real)
    individual = np.zeros(n)
    joint = 0.
    for i,value in enumerate(values):
        losses = np.array([miss[i>>k&1] for k in range(n)])
        individual += value**2*losses
        joint += value**2*np.prod(1-losses)
    d,p = map(float,pair(n,rule,a))
    per = float(individual.mean())
    observed = per*n if rule=="sum" else 1-joint
    independent = (.5+sqrt(max(0.,per*(1-per))))**n
    return dict(p=p,independent=independent,mean=per,loss=d,joint=float(joint),
                error=max(abs(d-observed),abs(p-measured),float(np.ptp(individual))))


def spectrum(n,rule,a):
    """Full inverse on the 2n spin space. Maximize separately on every X word."""
    size = 4**n
    projectors = [q.place(q.BELL,[j,n+j],2*n) for j in range(n)]
    eye = np.eye(size)
    perfect = np.linalg.multi_dot(projectors) if n>1 else projectors[0]
    if rule=="sum":
        loss = n*eye-sum(projectors)
    else:
        loss = eye-perfect
    # Lift the common nullspace by one, then restore its exact inverse weight.
    shifted = loss+float(a)*eye
    inverse = np.linalg.inv(shifted+perfect)+float(1/a-1/(1+a))*perfect
    residual = float(np.linalg.norm(shifted@inverse-eye,ord=np.inf))
    vectors = np.linalg.eigh(q.X)[1]
    result = []
    for word in range(2**n):
        sub = q.tensor(*(vectors[:,[(word>>j)&1]] for j in range(n)),np.eye(2**n))
        result.append(float(np.linalg.eigvalsh(sub.conj().T@inverse@sub)[-1]))
    d,p = pair(n,rule,a)
    return max(residual,max(abs(y-float(p/(a+d))) for y in result))


def erase():
    """Let the same two branches act again. A copy can leave in the meantime."""
    a,b = branches()
    read = np.vstack((a,b))/np.sqrt(2)
    undo = q.tensor((q.I+q.Z)/2,a)+q.tensor((q.I-q.Z)/2,b)
    unmarked = m.spin.propagate(read,m.spin.prepare())
    x = q.tensor(q.X,m.EYE)
    written = (unmarked+m.spin.propagate(x,unmarked))/2
    def returned(state):
        y = m.spin.propagate(undo,state)
        return m.spin.record(y[:32,:32]+y[32:,32:])["overlap"]
    # Measuring the isolated reference in X would reveal the undisturbed sign.
    early = float((np.trace(q.tensor(q.X,m.matrix(0,"X"))@unmarked).real+1)/2)
    leaked = float(
        (np.trace(q.tensor(q.X,q.X)@q.BELL).real+1)/2)
    return dict(early=early,restored=returned(unmarked),copied=returned(written),leaked=leaked)
