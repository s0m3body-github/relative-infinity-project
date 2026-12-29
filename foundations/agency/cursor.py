"""Direct sparse Hamiltonian on every clock label and all six dynamical qubits.

C and G give four invariant control sectors. No trace over work or analytic
clock reduction is used in the evolution.
"""
from functools import lru_cache
from math import comb, pi, sqrt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from . import branch_clock, rule

WORDS = "RAYDME"
N = 2**len(WORDS)


@lru_cache(None)
def gate(control, target, marked, c, g):
    op = np.eye(N)
    q = np.arange(N)
    if control:
        if control in ("C","G"):
            active = np.full(N, c if control=="C" else g)
        else:
            active = ((q >> (5-WORDS.index(control))) & 1)
        op = op[q ^ (active << (5-WORDS.index(target[0])))]
    if marked:
        r = 15/16
        rot = np.eye(N)
        for k in range(2,N,4):
            rot[k:k+2,k:k+2] = [[r,-sqrt(1-r*r)],[sqrt(1-r*r),r]]
        op = rot @ op
    return op


def build(path, frequency, c, g, marked, broken):
    rows, cols, values = [], [], []
    L = len(path)
    for j,(start,stop,a,b,role) in enumerate(path):
        if abs(start-stop)>1 or (j and path[j-1][1]!=start):
            raise ValueError("Nonlocal step")
        if broken and j==3:
            continue
        u = gate(a,b,marked and role=="use",c,g)
        i,k = u.nonzero()
        rows.append((j+1)*N+i)
        cols.append(j*N+k)
        values.append(u[i,k]*frequency*sqrt((j+1)*(L-j)))
    n = N*(L+1)
    f = coo_matrix((np.concatenate(values), (np.concatenate(rows),np.concatenate(cols))),
                   shape=(n,n)).tocsr()
    return f+f.T


def run(d, s, early, marked, c, g, *, broken=False):
    path = tuple(branch_clock.program(d,1,early,"active"))
    L = len(path)
    end = L*s
    w = pi/(2*end)
    h = build(path,w,c,g,marked,broken)
    z = np.zeros(h.shape[0], complex)
    z[0] = z[48] = sqrt(.5)
    _, mid, state = expm_multiply(-1j*end*h,z,start=0,stop=1,num=3,traceA=0.)
    def weight(x):
        return float(np.vdot(x,x).real)
    errors = []
    for x in (mid,state):
        hx = h@x
        errors.extend([abs(1-weight(x)), abs(np.vdot(x,hx)), abs(weight(hx)-w*w*L)])
    if not broken:
        prob = np.sum(abs(mid.reshape(-1,N))**2,axis=1)
        errors.append(float(max(abs(prob[j]-comb(L,j)/2**L) for j in range(L+1))))
    # Keep every component, including any clock tail outside the last label.
    t = state.reshape(L+1, 8, 8)
    rho = np.einsum("nik,njk->ij",t,t.conj())
    proj = (t[:,0:2,0::4]+t[:,6:8,0::4])/sqrt(2)
    return dict(endpoint=weight(t[-1]), answer=weight(t[:,:,4:]),
                F=rule.fidelity(rho,.5), full=weight(proj), rule=float(rule.memory(rho)[c]),
                game=rule.win(rule.records(rho),c), L=L, frequency=w,
                largest=float(np.max(abs(h.data))), duration=end, dimension=len(z),
                error=float(max(errors)))
