"""Bounded cell division without an embedding. The field only sees ordinary edges."""
from collections import Counter
import math
import random

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

RULES=("divide","share","double","cycle")
CAPS=(4,5,6,7,8,10)
SHAPES=tuple(f"{r}{c}" for r in RULES for c in CAPS)+("grid2","grid3","grid4")
SCALES=(4096,16384,65536)
BLOCKS=tuple(map(str,range(4)))
RADII=(1,2,4,8,16,32,64)
TIMES=(1,2,4,8,16,32,64,128,256)


def split(n,cap,rule,seed):
    # The only seed geometry is a four-cycle. Split one uniformly chosen
    # cell and reconnect every contact to at least one of the daughters.
    rng=random.Random(seed)
    links=[{(i-1)%4,(i+1)%4} for i in range(4)]
    history=[]
    for j in range(4,n):
        i=rng.randrange(j)
        old=sorted(links[i])
        rng.shuffle(old)
        if rule=="cycle":
            # Prefer a pair of existing neighbours linked to one another.
            # Ties use the same local random permutation as 'double'.
            old.sort(key=lambda t:-len(links[t] & links[i]))
        target={"divide":0,"share":1,"double":2,"cycle":2}[rule]
        shared=[k for k in old if len(links[k])<cap][:min(target,2*cap-2-len(old))]
        rest=[k for k in old if k not in shared]
        take=(len(rest)+rng.getrandbits(1))//2
        moved=set(rest[:take])
        links[i].difference_update(moved)
        links[i].add(j)
        links.append({i,*moved,*shared})
        for k in moved:
            links[k].remove(i)
            links[k].add(j)
        for k in shared:
            links[k].add(j)
        history.append((i,j))
    # CSR keeps a single entry per undirected neighbour in each row.
    idx=np.fromiter((k for row in links for k in sorted(row)),dtype=np.int32)
    ptr=np.cumsum([0]+[len(row) for row in links])
    return csr_matrix((np.ones(len(idx)),idx,ptr),shape=(n,n)),history


def torus(side,dimension):
    n=side**dimension
    grid=np.arange(n).reshape((side,)*dimension)
    a=np.stack([np.roll(grid,sign,axis=d).ravel()
                for d in range(dimension) for sign in (-1,1)],axis=1)
    return csr_matrix((np.ones(a.size),a.ravel(),np.arange(0,a.size+1,2*dimension)),shape=(n,n))


def pairs(a,history,seed):
    # Oldest surviving disjoint pairs no longer touching. Matched random
    # non-neighbours use the same number of extra single-use ports.
    rng=random.Random(seed)
    n=a.shape[0]
    used=set()
    direct=[]
    for i,j in history:
        if i not in used and j not in used and a[i,j]==0:
            direct.append((i,j))
            used.update((i,j))
            if len(direct)==n//64:
                break
    def random_pairs(count):
        ids=list(range(n))
        rng.shuffle(ids)
        result=[]
        for i,j in zip(ids[::2],ids[1::2]):
            if a[i,j]==0:
                result.append((i,j))
                if len(result)==count:
                    break
        if len(result)!=count:
            raise ValueError("insufficient free ports")
        return result
    if not history:
        direct=random_pairs(n//64)
    if not direct:
        raise ValueError("no former contacts")
    return direct,random_pairs(len(direct))


def overlay(a,edges):
    i,j=np.array(edges).T
    b=csr_matrix((np.ones(len(i)),(i,j)),shape=a.shape)
    return a+b+b.T


def distances(a,roots):
    return dijkstra(a,directed=True,indices=np.asarray(roots),unweighted=True)


def power(x,y,n):
    if not 0<x<=y<.40*n:
        return None
    return math.log2(y/x)


def probe(a,roots,budget):
    n=a.shape[0]
    degree=a.sum(axis=1).A1
    if max(degree)>budget or min(degree)==0:
        raise ValueError("service cap")
    dist=distances(a,roots)
    if not np.isfinite(dist).all():
        raise ValueError("split disconnected graph")
    balls={str(r):float((dist<=r).sum(axis=1).mean()) for r in RADII}
    # A pulse travels at most one hop per step. The symmetric lazy walk uses
    # a fixed number of slots, leaving unused slots idle at lower degree sites.
    dt=.5/budget
    p=np.zeros((n,len(roots)))
    p[roots,np.arange(len(roots))]=1.
    source=p.copy()
    potential=np.zeros_like(p)
    returns={}
    step=a*dt
    step.setdiag(1-degree*dt)
    for t in range(1,TIMES[-1]+1):
        potential+=dt*p
        p=step@p
        if t in TIMES:
            returns[str(t)]=float(p[roots,np.arange(len(roots))].mean())
    # L*potential = source - final pulse, so the unfinished transient
    # gives an exact per-ball remainder for flux, including irregular graphs.
    divergence=degree[:,None]*potential-a@potential
    rem=float(np.max(abs(divergence-source+p)))
    mass=float(max(abs(p.sum(axis=0)-1)))
    if max(rem,mass)>2.e-9:
        raise ArithmeticError("field balance")
    ds={str(t):2*math.log2(returns[str(t)]/returns[str(2*t)])
        if returns[str(2*t)]>5/n else None for t in TIMES[:-1]}
    volume={str(r):power(balls[str(r)],balls[str(2*r)],n) for r in RADII[:-1]}
    drop,flux,mean_current,cuts={},{},{},{}
    for r in RADII[:-1]:
        shifts,inside,cross,avg=[],[],[],[]
        for col,row in enumerate(dist):
            outer=row==r+1
            if not outer.any():
                continue
            select=row<=r
            val=potential[:,col]
            shifts.append(val[row==r].mean()-val[outer].mean())
            through=divergence[select,col].sum()
            # Exact cut size by counting adjacent shell pairs.
            count=(a@outer.astype(float))[row==r].sum()
            if count<=0:
                raise ArithmeticError("missing cut")
            inside.append(through)
            avg.append(through/count)
            cross.append(count)
        if shifts:
            for dest,values in ((drop,shifts),(flux,inside),(mean_current,avg),(cuts,cross)):
                dest[str(r)]=float(np.mean(values))
    def decay(r):
        first,last=str(r),str(2*r)
        if last not in flux or min(flux[first],flux[last])<.9 or volume[first] is None:
            return None
        return math.log2(mean_current[first]/mean_current[last])
    return dict(balls=balls,volume=volume,**{"return":returns},spectral=ds,
        radius=float(dist.mean()),mean_degree=float(degree.mean()),mass_error=mass,
        gauss_error=rem,potential_drop=drop,flux=flux,cut=cuts,current=mean_current,
        flux_exponent={str(r):decay(r) for r in RADII[:-2]})


def run(shape,size,block):
    size=int(size)
    seed=135771+int(block)
    if shape.startswith("grid"):
        d=int(shape[-1])
        a,h=torus(round(size**(1/d)),d),[]
        cap=2*d
    else:
        rule=next(r for r in RULES if shape.startswith(r))
        cap=int(shape[len(rule):])
        a,h=split(size,cap,rule,seed)
    n=a.shape[0]
    old,rand=pairs(a,h,seed+113)
    rng=random.Random(seed+112)
    roots=rng.sample(range(n),8)
    base=probe(a,roots,cap+1)
    out={}
    for name,p in (("remembered" if h else "random2",old),("random",rand)):
        sample=rng.sample(p,min(len(p),16))
        travel=distances(a,[i for i,j in sample])
        lengths=[int(travel[k,j]) for k,(i,j) in enumerate(sample)]
        if min(lengths)<2:
            raise ArithmeticError("pair already adjacent")
        measured=probe(overlay(a,p),roots,cap+1)
        out[name]=dict(initial_hops=lengths,enabled_hops=1,degree_budget=cap+1,
                       ordinary=measured,change_radius=measured["radius"]-base["radius"])
    return dict(shape=shape,size=str(size),block=block,seed=seed,roots=roots,n=n,
        degrees={str(k):v for k,v in sorted(Counter(np.diff(a.indptr).tolist()).items())},
        baseline=base,added=len(old),contacts=out)
