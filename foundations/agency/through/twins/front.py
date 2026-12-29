"""Information between a launch and first visit inferred from final visits only."""
from functools import lru_cache
from itertools import product
from math import sqrt
import numpy as np
from .core import vertices,h
from .route import episode
from .spin import Z,X,I,mean


@lru_cache(None)
def root():
    lo,hi = 0.,.25
    for _ in range(60):
        p = (lo+hi)/2
        if 16*p*(1-p)**3<1:
            lo = p
        else:
            hi = p
    return (lo+hi)/2


def line(v):
    return 1-h((1-v)/4)


def lower(v):
    t = 1-4*root()
    return line(v) if v>=t else max(0.,v)*line(t)/t


def H(p):
    p = np.clip(p,0.,1.)
    def xlog(x):
        return x*np.log2(np.maximum(1e-100,x))
    return -xlog(p)-xlog(1-p)


def floors(score):
    v = np.maximum(0,(score-2)/2)
    u = np.maximum(0,1-np.sqrt(np.maximum(0,2-score**2/4)))
    t = 1-4*root()
    return 1-H((1-v)/2),np.where(v<t,v*line(t)/t,1-H((1-v)/4)),1-H((1-u)/2)


def grid(table,den):
    # Directly mix the two rows of every joint outcome table for each local
    # channel. No assumption of symmetric errors or zero marginal bias.
    t = np.reshape(table,(2,2,2,2))
    rates = np.arange(den+1)/den
    chans = np.array(list(product(rates,repeat=2)))
    info,parts = [],[]
    for x in range(2):
        prob = t[x,0].sum(axis=1)
        info.append(H(chans@prob)-H(chans)@prob)
        out = (1-2*chans)@(t[x,:,:,0]-t[x,:,:,1]).T
        parts.append(out[:,0]+(-1)**x*out[:,1])
    score = parts[0][:,None]+parts[1][None,:]
    return score,info[0][:,None],info[1][None,:]


def compare(table,n,quantum=False):
    s,i,j = grid(table,n)
    single,mean_floor,q = floors(s)
    gap = max(0.,float(np.max(single-np.minimum(i,j))),float(np.max(mean_floor-(i+j)/2)))
    if quantum:
        gap = max(gap,float(np.max(q-np.minimum(i,j))),float(s.max()-sqrt(8)))
    return s,(i+j)/2,gap


def channels(index,n=16):
    table = list(vertices())[index]
    s,c,gap = compare(table,n)
    scaled = s*n
    if np.max(abs(scaled-np.rint(scaled)))>1e-12:
        raise ArithmeticError("grid")
    cost = np.full(8*n+1,np.inf)
    np.minimum.at(cost,np.rint(scaled).astype(int).ravel()+4*n,c.ravel())
    return dict(flags=[] if gap<1e-11 else ["vertex"],records=s.size,gap=gap,
                envelope=[[float(k/n-4),float(y)] for k,y in enumerate(cost) if np.isfinite(y)])


def biased(i):
    # Unlabelled mixtures. One channel must act on both hidden components.
    gap = 0.
    records = 0
    ver = np.array(list(vertices()))
    for t,u in product(ver,repeat=2):
        s,_,v = compare((i*t+(16-i)*u)/16,4)
        gap = max(gap,v)
        records += s.size
    return dict(flags=[] if gap<1e-11 else ["mixture"],records=records,gap=gap)


def quantum_scan(i):
    theta = np.pi*i/64
    psi = np.array([np.cos(theta),0,0,np.sin(theta)])
    gap = 0.
    records = 0
    def axis(k):
        a = np.pi*k/8
        return Z*np.cos(a)+X*np.sin(a)
    for k,j in product(range(9),repeat=2):
        A,B = (Z,axis(k)),(axis(j),axis(-j))
        row = [mean(np.kron(I+(-1)**a*A[x],I+(-1)**b*B[y]),psi)/4
               for x,y,a,b in product((0,1),repeat=4)]
        s,_,v = compare(row,8,True)
        gap = max(gap,v)
        records += s.size
    return dict(flags=[] if gap<1e-7 else ["quantum"],records=records,gap=gap)


def leakage(p):
    actual = episode("common",2,8,p)
    # Project the *same* local channel onto the hybrid (A, B's visit).
    # B's independently marginalized flip and the local channel both have rate p.
    shadow = episode("independent",2,8,p)
    diff = np.array(actual["records"])-np.array(shadow["records"])
    tv = float(abs(diff).sum()/8)
    s = actual["score"]-8*tv
    return dict(S=actual["score"],shadow=shadow["score"],tv=tv,info=actual["one"],
                residual=max(0.,s-shadow["score"],lower((s-2)/2)-actual["one"]))


def convex_check(rows):
    """Minimize over all labelled mixtures on the actual finite channel grid."""
    from scipy.optimize import linprog
    data = np.array([r for t in rows for r in t["envelope"]])
    errors = []
    for i in range(65):
        v = i/64
        opt = linprog(data[:,1],A_ub=-data[None,:,0],b_ub=[-2-2*v],
                      A_eq=np.ones((1,len(data))),b_eq=[1.],method="highs")
        if not opt.success:
            raise ValueError(opt.message)
        errors.append(float(opt.fun-lower(v)))
    return [min(errors),max(errors)]
