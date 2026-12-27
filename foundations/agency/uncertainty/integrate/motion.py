"""Six distinguishable labels. Only the six velocity slots travel on straight rays."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import floor, pi, sin, cos
import numpy as np
from . import carrier as c, exact

q,h = c.d.q,c.d.h
PAIRS = tuple(combinations(range(6),2))
PERMS = tuple(permutations(range(6)))
INDEX = {p:i for i,p in enumerate(PERMS)}
G = {e:q.place(q.gate(),e,4) for e in combinations(range(4),2)}
Z = np.array([1-2*(np.arange(16)>>(3-i)&1) for i in range(4)])
ANGLES = (0.,.00001,.001,.02,.1,-.1,.4,pi/2)


def start(key,slot):
    if slot in ("0","1"):
        xy = exact.FIRST["pair"+str(key)]["examples"][slot]
        x,y = F(xy["x"]),F(xy["y"])
    else:
        j = int(slot)
        x,y = F(7*j+5,257),F(11*j+2,389)
    return (*h.POSITIONS,x,y),tuple(map(F,(*h.SPEEDS,*c.d.SPEEDS[key])))


@lru_cache(None)
def crossings(x,v):
    # All pairwise ray intersections. Label occupations are unknown here.
    queue = []
    assert len(set(x))==6 and all((12*s)%1==0 for s in v)
    for i,j in PAIRS:
        if v[i]==v[j]:
            continue
        a,b = x[i]-x[j],v[i]-v[j]
        lo,hi = sorted((a,a+12*b))
        for k in range(floor(lo)+1,floor(hi)+1):
            queue.append(((k-a)/b,i,j))
    last = {}
    for t,i,j in sorted(queue):
        assert 0<t<12 and t not in (last.get(i),last.get(j)), (t,i,j)
        last[i]=last[j]=t
    assert len(queue)==sum(abs(12*(v[i]-v[j])) for i,j in PAIRS)
    return sorted(queue)


def scatter_check(t):
    # Opposite assignments of the same velocities at a contact.
    swap = np.array([[0,1],[1,0]])
    a = cos(t)*np.eye(2)+1j*sin(t)*swap
    return float(np.linalg.norm(a.conj().T@a-np.eye(2)))


def reflect(i,j,branch,active,both):
    i,j = sorted((i,j))
    return active and i<4<=j and (both or (branch>>(5-j))&1)


def reroute(x,v,branch,both):
    # Independent deterministic scattering calculation. Follow named
    # particles, recomputing future meetings after each exchange.
    clock = F(0)
    y,w = list(x),list(v)
    seen = []
    while True:
        candidates = []
        for i,j in PAIRS:
            if w[i]!=w[j]:
                gap = (y[j]-y[i])%1 if w[i]>w[j] else (y[i]-y[j])%1
                candidates.append(((gap or 1)/abs(w[i]-w[j]),i,j))
        dt = min(row[0] for row in candidates)
        if clock+dt>12:
            y = [(a+(12-clock)*b)%1 for a,b in zip(y,w)]
            break
        y = [(a+dt*b)%1 for a,b in zip(y,w)]
        clock += dt
        tied = set()
        for delta,i,j in candidates:
            if delta!=dt:
                continue
            assert not (tied&{i,j}) and y[i]==y[j]
            tied.update((i,j))
            seen.append((clock,i,j))
            if reflect(i,j,branch,True,both):
                w[i],w[j] = w[j],w[i]
    assert sum(w)==sum(v) and sum(a*a for a in w)==sum(a*a for a in v)
    endpoint = tuple(y.index(a) for a in x)
    assert all(w[b]==v[j] for j,b in enumerate(endpoint))
    return endpoint,sorted(seen)


def evaluate(out):
    # out[occupation,assignment] is the operator on the four register spins.
    # Trace both path and register, retaining all off-diagonal carrier terms
    # whose mechanical records coincide. No postselection.
    rho = np.einsum("asij,bsij->ab",out,out.conj())/64
    fidelity = float(np.sum(abs(np.trace(out,axis1=-2,axis2=-1))**2)/1024)
    prob = np.sum(abs(out)**2,axis=(2,3))/16
    gram = np.einsum("asji,asjk->aik",out.conj(),out)
    err = max(np.linalg.norm(gram-np.eye(16)),np.linalg.norm(rho.diagonal()-.25))
    return dict(error=float(err),fidelity=fidelity,negative=c.d.p.negativity(rho),
                record=float(1-prob[:,0].mean()),outside=prob[:,0].tolist(),
                detector=c.d.measure(rho)["total"],
                real=rho.real.tolist(),imag=rho.imag.tolist())


def ends(x,v,active,both,rerun=False):
    routes,swaps,changed = [],[],[]
    ops = np.zeros((4,len(PERMS),16,16),complex)
    for b in range(4):
        labels = list(range(6))
        u = np.eye(16,dtype=complex)
        count = moved = 0
        events = []
        for t,i,j in crossings(x,v):
            l,r = sorted((labels[i],labels[j]))
            events.append((t,l,r))
            moved += (l,r)!=(i,j)
            if r<4:
                u = G[l,r]@u
            if l<4<=r and b>>(5-r)&1:
                u *= Z[l,:,None]
            if reflect(l,r,b,active,both):
                u *= 1j
                labels[i],labels[j] = labels[j],labels[i]
                count += 1
        path = tuple(labels)
        if rerun:
            assert reroute(x,v,b,both)==(path,sorted(events))
        routes.append(INDEX[path])
        ops[b,INDEX[path]] = u
        swaps.append(count)
        changed.append(moved)
    return dict(**evaluate(ops),routes=routes,exchanges=swaps,reassigned=changed)


@lru_cache(None)
def classes(i,j,branch,both):
    # Split the receiver addresses by the actual labels at this event.
    sets = {pair:[] for pair in G}
    z = {l:[] for l in range(4)}
    dst,src = [],[]
    for k,path in enumerate(PERMS):
        l,r = sorted((path[i],path[j]))
        if r<4:
            sets[l,r].append(k)
        if l<4<=r and branch>>(5-r)&1:
            z[l].append(k)
        if reflect(l,r,branch,True,both):
            alt = list(path)
            alt[i],alt[j] = alt[j],alt[i]
            dst.append(k)
            src.append(INDEX[tuple(alt)])
    assert set(src)==set(dst)
    return sets,z,dst,src


def amplitudes(x,v,theta,both):
    out = np.zeros((4,len(PERMS),16,16),complex)
    out[:,0] = np.eye(16)
    a,b = cos(theta),1j*sin(theta)
    for _,i,j in crossings(x,v):
        for branch in range(4):
            ops = out[branch]
            sets,z,dst,src = classes(i,j,branch,both)
            for pair,rows in sets.items():
                ops[rows] = G[pair]@ops[rows]
            for l,rows in z.items():
                if rows:
                    ops[rows] *= Z[l,:,None]
            if dst:
                ops[dst] = a*ops[dst]+b*ops[src]
    return evaluate(out)
