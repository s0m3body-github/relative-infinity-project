"""Accessible parity tests of unseen, correlated signs on the repair gates."""
from functools import lru_cache
from itertools import product
from math import pi
import numpy as np
from . import history as h, readout as r

MEETINGS = h.EDGES*12
SITES = tuple(i for edge in MEETINGS for i in edge)
LAWS = ("fixed","one","body","lap","meeting","repeat","fresh","preloaded","tape","short")


def eliminate(rows):
    # Bit zero is the constant. Other bits are the fresh -Y factors.
    pivot = {}
    for value in rows:
        while value>1:
            j = value.bit_length()-1
            if j not in pivot:
                pivot[j] = value
                break
            value ^= pivot[j]
        if value==1:
            return None
    return pivot


def solve(pivot,seed):
    select = seed|1
    for j in sorted(pivot):
        if (select & pivot[j]).bit_count()%2:
            select ^= 1<<j
    return select>>1


@lru_cache(None)
def constraints(start,access,count):
    bits = list(map(h.p.XZ.get,start))
    rows = []
    for t,(i,j) in enumerate(MEETINGS[:count]):
        (x,z),(y,w) = bits[i],bits[j]
        bits[i],bits[j] = (x^y^z,z^y),(y^x^w,w^x)
        for k,site in enumerate((i,j)):
            a,b = bits[site]
            d = 2<<(2*t+k)
            if not access>>site&1:
                rows.extend((a,d))
            bits[site] = (a,b^d)
    return rows,[v for pair in bits for v in pair]


@lru_cache(None)
def groups(law):
    # Each nonnegative group receives one independent fair polarity.
    if law in ("tape","short"):
        rows,end = constraints(h.ZERO,15,len(MEETINGS))
        pivots = eliminate(rows+end)
        free = [j for j in range(1,len(SITES)+1) if j not in pivots]
        # Combine all eight pivots with one free bit that leaves the
        # corresponding parity equation independent of the other free bits.
        pair = next(j for j in free if solve(pivots,1<<j).bit_count()%2)
        plan = [pair if j in pivots else j for j in range(1,len(SITES)+1)]
        if law=="short":
            first,second = [j for j in free if j!=pair][:2]
            plan = [first if x==second else x for x in plan]
        return tuple(plan)
    return tuple(dict(fixed=-1,one=0,body=i,lap=j//26,meeting=j//2,
                      repeat=j%26,fresh=j,preloaded=j)[law] for j,i in enumerate(SITES))


@lru_cache(None)
def masks(law,count):
    bins = {}
    for j,k in enumerate(groups(law)[:2*count]):
        if k>=0:
            bins[k] = bins.get(k,0) | 2<<j
    return list(bins.values())


def system(law,access,start=h.ZERO,end=h.ZERO,count=len(MEETINGS)):
    rows,bits = constraints(start,access,count)
    last = [v for w in end for v in h.p.XZ[w]]
    return eliminate(rows+masks(law,count)+[a^b for a,b in zip(bits,last)])


def emit(select,start=h.ZERO,count=len(MEETINGS)):
    active,sign,ops = start,1,[]
    for k,edge in enumerate(MEETINGS[:count],1):
        phase,active = h.contact(active,edge)
        sign *= phase
        for site in edge:
            active,axis,phase = h.visit(active,site,select&1)
            select >>= 1
            sign *= phase
            if axis!="I":
                ops.append((k,site,axis))
    return active,sign,ops


def resolve(law,access):
    pivot = system(law,access)
    size = len(SITES)-len(pivot)
    launch,returned = [],[]
    for w in "XYZ":
        a = w+"III"
        launch.append(system(law,access,start=a) is not None)
        returned.append(system(law,access,end=a) is not None)
    row = dict(checks=size,launch=launch,returned=returned,groups=len(masks(law,156)))
    if size:
        j = next(i for i in range(1,len(SITES)+1) if i not in pivot)
        select = solve(pivot,1<<j)
        end,sign,word = emit(select)
        assert end==h.ZERO and all(access>>i&1 for _,i,_ in word)
        assert all(not ((select & (a>>1)).bit_count()%2) for a in masks(law,156))
        row.update(witness=word,sign=sign)
    return row


def additional(law):
    # A sign of any nonempty output or reference Pauli can participate in
    # a joint stabilizer iff the corresponding affine system is consistent.
    ranks = []
    for prior in (False,True):
        n = 0
        for w in product("IXYZ",repeat=4):
            a = "".join(w)
            n += (system(law,15,start=a) if prior else system(law,15,end=a)) is not None
        assert n&(n-1)==0
        ranks.append(n.bit_length()-1)
    return ranks


def prefix(law):
    # Direct amplitudes for all 1,024 branches. No binary propagation.
    count = 5
    k = np.eye(16,dtype=complex)[None,:,:]
    table = r.memories(pi/2)[[1,3]]
    for pair in MEETINGS[:count]:
        k = r.gate(pair)@k
        for site in pair:
            factor = table[:,np.arange(16)>>(3-site)&1]
            k = (factor[:,None,:,None]*k[None,:,:,:]).reshape(-1,16,16)
    a = k.reshape(len(k),-1)/4
    idx = np.arange(len(a))
    labels = np.zeros_like(idx)
    for mask in masks(law,count):
        labels = 2*labels+np.array([(int(i)&(mask>>1)).bit_count()%2 for i in idx])
    rho = a@a.conj().T*(labels[:,None]==labels[None,:])
    rank = 1<<len(system(law,15,count=count))
    err = max(abs(np.trace(rho)-1),abs(np.trace(rho@rho)*rank-1),
              np.linalg.norm(rho@rho*rank-rho),np.linalg.norm(rho.diagonal()-1/len(a)))
    return dict(error=float(err),rank=rank,checks=2*count-len(system(law,15,count=count)))


def identified(law,access):
    row = resolve(law,access)
    err = 0.
    if "witness" in row:
        word = row["witness"]
        clean = r.expectation(h.ZERO,h.ZERO,12,word)
        lost = r.expectation(h.ZERO,h.ZERO,12,word,visibility=0.)
        err = max(abs(clean-row["sign"]),abs(lost))
    if access==15:
        out,prior = additional(law)
        row.update(joint_output=row["checks"]+out,joint_reference=row["checks"]+prior)
        err = max(err,abs(row["joint_output"]+row["groups"]-len(SITES)),
                  abs(row["joint_reference"]-row["joint_output"]))
        row["pattern"] = groups(law)
        # Re-evaluate the installed X decoder using just its actual contacts.
        pattern = []
        for start,end,early in (("XIII",h.ZERO,True),(h.ZERO,"XIII",False)):
            x = h.path(start,end,access,12,early=early)
            u = {(t,i):w for t,i,w in x["word"]}
            d = sum(1<<j for j,i in enumerate(SITES) if u.get((j//2+1,i)) in ("X","Y"))
            pattern.append(all(not ((d&(a>>1)).bit_count()%2) for a in masks(law,156)))
        row["installed"] = pattern
        if law=="body" and not all(pattern):
            err = 1.
    return dict(flags=[] if err<1e-10 else ["observation"],error=err,**row)
