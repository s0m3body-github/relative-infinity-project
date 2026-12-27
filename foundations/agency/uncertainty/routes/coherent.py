"""Trusted quantum reference. Exact dimension and budget calculations."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, sqrt
import numpy as np


def blocks(n):
    # Key is twice the spin, value is the number of copies.
    return {n-2*k:comb(n,k)-(comb(n,k-1) if k else 0) for k in range(n//2+1)}


def independent(n):
    dims = {0:1}
    for _ in range(n):
        nxt = {}
        for j,d in dims.items():
            for new in (j+1,j-1):
                if new>=0:
                    nxt[new] = nxt.get(new,0)+d
        dims = nxt
    return dims


@lru_cache(maxsize=None)
def best(n):
    return max(blocks(n).items(),key=lambda x:x[1])


@lru_cache(maxsize=None)
def drop(m,b):
    """Minimum probability of failing to exclude all ports. Exact terminal rule."""
    if not m:
        return F(0),0
    if b<3*m:
        return F(1),0
    return min((((d-1)*drop(m-1,b-n)[0]+drop(m,b-n)[0])/d,n)
               for n in range(3,b+1) for d in [best(n)[1]])


def uniform(m,b,n):
    trials = b//n
    d = best(n)[1]
    return F(sum(comb(trials,x)*(d-1)**x for x in range(min(m,trials+1))),d**trials)


def highest(n,spin):
    """Construct independent highest weights from the kernel of total raising."""
    k = (n-spin)//2
    dim = 1<<n
    raising = np.zeros((dim,dim))
    for j in range(dim):
        for i in range(n):
            if (j>>i)&1:
                raising[j^(1<<i),j] = 1.
    cols = [i for i in range(dim) if i.bit_count()==k]
    _,sv,v = np.linalg.svd(raising[:,cols],full_matrices=False)
    top = np.zeros((sum(sv<1e-10),dim))
    top[:,cols] = v[sv<1e-10]
    basis = [top]
    for r in range(1,spin+1):
        basis.append(basis[-1]@raising/sqrt(r*(spin-r+1)))
    return np.stack(basis)


def couple(n):
    """Separate Clebsch-Gordan construction by adjoining one spin at a time."""
    family = {0:np.ones((1,1,1))}
    for _ in range(n):
        out = {}
        for j,t in family.items():
            g,d,h = t.shape
            up = np.zeros((g+1,d,2*h))
            down = np.zeros((g-1,d,2*h))
            for r in range(g):
                up[r,:,::2] = sqrt((g-r)/g)*t[r]
                up[r+1,:,1::2] = sqrt((r+1)/g)*t[r]
                if r:
                    down[r-1,:,::2] = -sqrt(r/g)*t[r]
                    down[r-1,:,1::2] = sqrt((g-r)/g)*t[r-1]
            out.setdefault(j+1,[]).append(up)
            if j:
                out.setdefault(j-1,[]).append(down)
        family = {j:np.concatenate(ts,axis=1) for j,ts in out.items()}
    return family


def turn(axis,angle):
    x,y,z = np.asarray(axis)/np.linalg.norm(axis)
    s = np.array([[z,x-1j*y],[x+1j*y,-z]])
    return np.cos(angle/2)*np.eye(2)-1j*np.sin(angle/2)*s


def product(ops):
    u = np.eye(1)
    for op in ops:
        u = np.kron(u,op)
    return u


def probability(basis,op):
    """Test the returned multiplicity with the reference, sum the unused spin."""
    d = basis.shape[1]
    psi = basis[0]@op.T
    entries = np.einsum("gij,ij->gi",basis.conj(),psi)/d
    return (float(np.sum(abs(entries.sum(axis=1))**2)),float(np.sum(abs(entries)**2)))


def record(d,v):
    """Environment states with common overlap v. Explicit dilation and readout."""
    gram = (1-v)*np.eye(d)+v*np.ones((d,d))
    eig,U = np.linalg.eigh(gram)
    vectors = (U*np.sqrt(np.maximum(eig,0)))@U.T if v<1 else np.ones((d,d))/sqrt(d)
    p = float(np.sum(abs(vectors.sum(axis=0)/d)**2))
    guess = float(np.sum(abs(np.diag(vectors))**2)/d)
    # A perfect copy in the chosen alternative basis has v=0.
    ceiling = (sqrt(p/d)+sqrt((d-1)*max(0.,1-p)/d))**2
    return p,guess,ceiling
