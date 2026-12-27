"""Distinguish a quantum channel across flights from entanglement supplied within one."""
from itertools import product
from math import sqrt, ceil, log
import numpy as np
from . import pair

I,X,Z,H = pair.I,pair.game.X,pair.Z,pair.H


def coherent(n):
    # Propagate pure branches with one common zero-mean mark at every return.
    # Work in the decoded labels. Each controlled hit appends its two occupations.
    state = np.zeros((4**n,4**n))
    for signs in product(range(2),repeat=n-1):
        a = np.ones((4,1))/2
        for j in range(n):
            a = (a[:,:,None]*np.eye(4)[:,None,:]).reshape(4,-1)
            if j<n-1:
                if signs[j]:
                    a = np.kron(Z,Z)@a
                a = np.kron(H,H)@a
        state += a.T@a/2**(n-1)
    return state


def classical(n):
    # No quantum system passed between flights. Emit an entangled pair locally.
    total = np.zeros((4**n,4**n))
    weights = np.zeros((4,)*n)
    for bits in product(range(2),repeat=n+1):
        old = 0
        wave = np.ones(1)
        word = []
        for j in range(n):
            parity = bits[j]
            sign = old^bits[j+1]
            old = parity
            cell = np.zeros(4)
            cell[parity] = 1/sqrt(2)
            cell[3-parity] = (-1)**sign/sqrt(2)
            wave = np.kron(wave,cell)
            word.append(2*parity+sign)
        total += np.outer(wave,wave)/2**(n+1)
        weights[tuple(word)] += 1
    return total,weights


def same(n):
    emitted,weights = classical(n)
    error = np.linalg.norm(coherent(n)-emitted)
    if n==3:
        basis = pair.flight.axes(n)
        error = max(error,np.linalg.norm(basis@emitted@basis.T-pair.stream(0.,1,1,"live")))
    rank = int(np.linalg.matrix_rank(weights.reshape(4**(n//2),-1)))
    ok = rank==(1 if n==1 else 4) and error<1e-10
    return dict(flags=[] if ok else ["relay"],error=error,rank=rank,n=n)


def decoded(lam,c):
    # Two distinct interactions with one common visibility and private signs.
    joint = np.array([1+2*lam+c,1-c,1-c,1-2*lam+c])/4
    assert min(joint)>-1e-13
    out = np.zeros((64,64))
    start = np.ones((4,1))/2
    for i,j in product(range(4),repeat=2):
        a = start
        for tag in (i,j,None):
            a = (a[:,:,None]*np.eye(4)[:,None,:]).reshape(4,-1)
            if tag is not None:
                phase = np.kron(Z if tag&2 else I,Z if tag&1 else I)
                a = np.kron(H,H)@phase@a
        out += joint[i]*joint[j]*(a.T@a)
    return out


def single(rho,broken=False):
    # Product instrument across flights. Read v1 in X, v2,v3,u3 in Z.
    measure = np.kron(np.kron(I,H),np.eye(16))
    post = measure@rho@measure.T
    result = np.zeros((4,4))
    for a,b,z,w in product(range(2),repeat=4):
        ids = [32*r+16*a+8*s+4*b+2*z+w for r,s in pair.LABELS]
        block = post[np.ix_(ids,ids)]
        fix = np.kron(Z if a^b else I,Z if z and not broken else I)
        result += fix@block@fix
    return result


def rates(rho,cosine,sine):
    # Fixed tilt for every setting. Do not select frames or accepted runs.
    length = sqrt(cosine*cosine+sine*sine)
    if not length:
        cosine,length = 1.,1.
    xz = float(np.trace(rho@np.kron(X,Z)))
    zx = float(np.trace(rho@np.kron(Z,X)))
    total,error = 0.,0.
    for x,y in pair.LABELS:
        left = (X,Z)[x]
        right = (cosine*Z+(-1)**y*sine*X)/length
        p = np.array([[np.trace(rho@np.kron(I+(-1)**a*left,I+(-1)**b*right))/4
                       for b in range(2)] for a in range(2)])
        error = max(error,abs(p.sum()-1),max(abs(p.sum(axis=0)-.5)),max(abs(p.sum(axis=1)-.5)))
        total += sum(p[a,a^(x*y)] for a in range(2))/4
    return float(total),xz,zx,error


def play(lam,c,cosine,sine):
    out = decoded(lam,c)
    rho = single(out)
    score,u,v,error = rates(rho,cosine,sine)
    old = rates(rho,1,1)[0]
    broken = rates(single(out,True),cosine,sine)[0]
    basis = pair.flight.axes(3)
    both = pair.game.pointer(pair.retain(pair.read(basis@out@basis.T),1,1))[0]
    norm = sqrt(cosine**2+sine**2)
    expect = .5+((c*cosine+lam*sine)/norm if norm else c)/4
    error = max(error,abs(u-c),abs(v-lam),abs(score-expect),abs(both-.5-c/2**1.5))
    return dict(flags=[] if error<1e-10 else ["instrument"],visibility=lam,common=c,
                tilt=[cosine,sine],score=score,linear=abs(u)+abs(v),both=both,
                old=old,broken=broken,error=float(error),
                trials=ceil(2*log(100)/(score-.75)**2) if score>.75+1e-10 else None)
