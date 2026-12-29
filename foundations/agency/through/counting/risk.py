"""Pointwise and average error contracts for the same transparent operation slots."""
from fractions import Fraction as F
from math import atan,exp,log,log2,pi,sqrt
import numpy as np


def volume(n,k):
    total = term = 1
    for j in range(k):
        term = term*(n-j)//(j+1)
        total += term
    return total


def constant(n,b):
    if n%2 or not 0<=2*b<n:
        raise ValueError("use even n with distinct extreme reports")
    return F(2*volume(n,n//2-b-1),1<<n)


def bypass(n,b,epsilon):
    width = 2*b+1
    reports = [min(n-b,b+i) for i in range(0,n+1,width)]
    g = len(reports)
    mass = min(F(1),epsilon*g/(g-1))
    # Count valid blind answers on every possible weight, including both endpoints.
    delta = [0]*(n+2)
    for y in reports:
        delta[y-b] += 1
        delta[y+b+1] -= 1
    val,minimum = 0,g
    for step in delta[:-1]:
        val += step
        minimum = min(minimum,val)
    worst = mass*(1-F(minimum,g))
    joint = mass+(1-mass)*F(volume(n,b),1<<n)
    return dict(mass=str(mass),worst=str(worst),minimum=minimum,groups=g,achieve=float(joint))


def bound(n,b,epsilon,a):
    # The high half is wrong on low inputs unless their count gets within b of half.
    exponent = -n*(a-2*b/n)**2/2
    tail = exp(exponent)
    failure = epsilon+(1-epsilon)*tail
    log_failure = log(failure) if epsilon else exponent
    omega = 1-4/pi*atan(sqrt(a))
    cut = min(1.,2*exp(omega*log_failure))
    t = sqrt(failure)
    h = a/sqrt(1-a*a)
    point = 1.
    if failure<.5:
        point = ((t/sqrt(2)+h*sqrt(.5+h*h-failure))/(.5+h*h))**2
    return cut,point


def robust(n,b,epsilon):
    if n%2 or not 0<=2*b<n or not 0<=epsilon<=1:
        raise ValueError("need even n, a strict count window and a probability")
    left = 2*b/n
    samples = [left+(1-left)*j/512 for j in range(1,512)]
    rows = [bound(n,b,epsilon,a) for a in samples]
    c,i = min((v[0],k) for k,v in enumerate(rows))
    p,j = min((v[1],k) for k,v in enumerate(rows))
    return dict(cut=c,point=p,a_cut=samples[i],a_point=samples[j],upper=min(c,p))


def stress(n,seed):
    """No measurement labels enter the device. Append an inaccessible environment."""
    rng = np.random.default_rng(seed)
    s = 4+2*(seed%3)
    eye = np.eye(s)
    def unitary():
        return np.linalg.qr(rng.normal(size=(s,s))+1j*rng.normal(size=(s,s)))[0]
    start = unitary()[:,0]
    read = unitary()
    gates = []
    for j in range(n):
        basis = unitary()[:,:1+j%(s-1)]
        gates.append(eye-2*basis@basis.conj().T)
    weights = np.array([k.bit_count() for k in range(1<<n)])
    # Only the first factor of the readout is inspected.
    failmask = np.array([n//8, n-n//8])
    wrong = abs(weights[:,None]-failmask)>n//8
    gap = xor = 0.
    totals = []
    for order in (gates,gates[::-1]):
        states = np.array([start])
        for r in order:
            states = np.vstack((states,states@r.T))
        states = states@read.T
        totals.append(float(np.linalg.norm(states.mean(axis=0))**2))
        probs = (abs(states.reshape(1<<n,2,-1))**2).sum(axis=2)
        err = min(1.,float((probs*wrong).sum(axis=1).max()))
        gap = max(gap,totals[-1]-robust(n,n//8,err)["upper"])
        # A simultaneous Gram matrix would have a constant overlap along a fixed XOR.
        dot = (states.conj()*states[np.arange(1<<n)^2]).sum(axis=1)
        xor = max(xor,float(np.max(abs(dot-dot[0]))))
        def evaluate(z):
            v = start
            for g in order:
                v = ((1+z)*v+(1-z)*(g@v))/2
            return read@v
        fair = evaluate(0.)
        for z in (0.,.31,-.67,.54j,*np.exp(2j*pi*np.arange(n+1)/(n+1))):
            vec = evaluate(z)
            direct = (((1+z)/2)**(n-weights)*((1-z)/2)**weights)@states
            gap = max(gap,float(np.max(abs(vec-direct))))
            if abs(z)>.999:
                gap = max(gap,abs(float(np.linalg.norm(vec))-1))
            else:
                x,y = np.linalg.norm(fair)**2,np.linalg.norm(vec)**2
                gap = max(gap,float(abs(1-fair.conj()@vec)**2*(1-abs(z)**2)-(1-x)*(1-y)))
    return dict(error=gap,xor=xor,order=abs(totals[0]-totals[1]),words=2*(1<<n))


def risk(n):
    b = n//8
    blind = constant(n,b)
    rows = []
    gap = 0.
    for e in (F(0),F(1,10**9),F(1,10**4),F(1,100),F(1,10),F(1,2),F(3,4)):
        mix = bypass(n,b,e)
        limit = robust(n,b,float(e))
        gap = max(gap,mix["achieve"]-limit["upper"],float(F(mix["worst"])-e))
        rows.append(dict(epsilon=str(e),**mix,**limit))
    return dict(n=n,b=b,rows=rows,average=float(blind),
                average_bits=log2(blind.denominator)-log2(blind.numerator),error=gap)
