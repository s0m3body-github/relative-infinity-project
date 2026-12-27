"""Distinguishable records and entanglement dimension across a fixed flight cut."""
from fractions import Fraction
from itertools import product, combinations
from math import sqrt
import numpy as np
from . import bridge, pair


def frames():
    # Columns labelled by Z Z parity, then X X sign.
    return pair.flight.axes(1)


def core(f):
    return np.array([[f**((a^b).bit_count())/4 for b in range(4)] for a in range(4)])


def exposed(rho):
    # Right record returns T before D. The edge has a minus on index 11.
    basis = np.kron(frames(),frames()[:,[0,2,1,3]])@np.kron(pair.CZ,np.eye(4))
    return basis.T@rho@basis


def reduced(state,n,k):
    # Remove phase gates internal to either side, leaving one crossing edge.
    index = np.arange(4**n)
    signs = np.ones(4**n)
    for t in range(1,n):
        if t==k:
            continue
        tag = (index//4**(n-t-1))%16
        signs *= np.array([(-1)**((j & (j>>2)).bit_count()) for j in range(16)])[tag]
    out = signs[:,None]*state*signs[None,:]
    d,r = 4**(k-1),4**(n-k-1)
    return np.einsum("aibajb->ij",out.reshape(d,16,r,d,16,r))


def mixed(n,f):
    # Emission followed by the shared mark and two Hadamards. Compare
    # every computational block, including coherences across the split.
    x = np.ones((4,1,4,1))/4
    h = np.kron(pair.H,pair.H)
    loss = pair.gram(f,(1,1))
    for j in range(n):
        d = 4**j
        if j==n-1:
            y = np.zeros((4*d,4*d))
            for a in range(4):
                y[a::4,a::4] = x[a,:,a,:]
            return y
        y = np.zeros((4,4*d,4,4*d))
        for a,b in product(range(4),repeat=2):
            y[a,a::4,b,b::4] = x[a,:,b,:]*loss[a,b]
        x = np.einsum("ia,axby,jb->ixjy",h,y,h,optimize=True)


def split(n,k,f=.5):
    state = mixed(n,f)
    edge = reduced(state,n,k)
    pt = np.linalg.eigvalsh(edge.reshape(4,4,4,4).transpose(2,1,0,3).reshape(16,16))
    # Resolve each flight separately. Compare the entire word law.
    basis = frames()
    for _ in range(1,n):
        basis = np.kron(basis,frames())
    probs = (basis*(state@basis)).sum(axis=0)
    _,tape = bridge.classical(n)
    rank = int(np.linalg.matrix_rank(probs.reshape(4**k,-1),tol=1e-10))
    error = max(abs(probs-tape.ravel()/2**(n+1)))
    if k<n-1:
        target = np.zeros_like(edge)
        target[::5,::5] = core(f)
        error = max(error,np.linalg.norm(exposed(edge)-target),abs(min(pt)+f/4))
    else:
        # Last site maximally mixed before the edge, a classical control.
        blocks = edge.reshape(4,4,4,4)
        error = max(error,abs(min(0.,min(pt))),max(np.linalg.norm(blocks[:,i,:,j])
                    for i,j in product(range(4),repeat=2) if i!=j))
    ok = rank==(2 if k==n-1 else 4) and error<1e-10
    return dict(flags=[] if ok else ["split"],n=n,k=k,f=f,rank=rank,
                least=float(min(pt)),error=float(error))


def decomposition(f,k):
    # Work in the correlated basis. A PSD block on k corners is a
    # mixture of pure vectors of Schmidt rank at most k.
    want = core(f)
    if k==1:
        parts = [np.diag(np.eye(4)[i]/4) for i in range(4)]
    if k==2:
        parts = [np.diag(np.full(4,(1-2*f-f*f)/4))]
        for i,j in combinations(range(4),2):
            v = np.eye(4)[i]+np.eye(4)[j]
            parts.append(want[i,j]*np.outer(v,v))
    if k==3:
        seed = np.array([[1-f*f,f/2,f/2,0],[f/2,f*f/2,f*f/2,0],
                         [f/2,f*f/2,f*f/2,0],[0,0,0,0]])/4
        parts = [seed[np.ix_(idx,idx)] for idx in (np.arange(4)^i for i in range(4))]
    if k==4:
        parts = [want]
    return float(max(np.linalg.norm(sum(parts)-want),
                     -min(np.linalg.eigvalsh(v).min() for v in parts)))


def depth(d):
    f = Fraction(15,16)**d
    # Necessity: edge sum at most one for pairs. For triples use the
    # symmetric PSD seed. In the exclusion region its best B is f^2/2.
    k = 1 if f==0 else 2 if 2*f+f*f<=1 else 3 if 2*f*f<=1 else 4
    if k==4:
        assert 3*f*f>1 and (1-f*f)*f*f<f*f/2
    if k==3:
        assert f*f/2<=(1-f*f)*f*f and 2*f+f*f>1
    err = decomposition(float(f),k)
    return dict(flags=[] if err<1e-11 else ["block"],number=k,d=d,visibility=float(f),error=err)


def endpoint(j):
    f,k = [(0.,1),(sqrt(2)-1,2),(1/sqrt(2),3),(1.,4)][j]
    err = decomposition(f,k)
    return dict(flags=[] if err<1e-11 else ["endpoint"],number=k,visibility=f,error=err)
