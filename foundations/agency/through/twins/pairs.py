"""Partial identification of a binary reader by simultaneous physical interventions."""
from itertools import product,combinations_with_replacement
from collections import Counter
from functools import lru_cache


def limits(n,i,j,columns):
    """Counts of A0+, A1+, and triples (B+, A0+B+, A1+B+) for each B setting."""
    low,high = abs(i-j),min(i+j,2*n-i-j)
    for count,p,q in columns:
        lo = hi = 0
        for weight,u,v in ((count,p,q),(n-count,i-p,j-q)):
            if not (0<=u<=weight and 0<=v<=weight):
                raise ValueError("inconsistent table")
            lo += abs(u-v)
            hi += min(u+v,2*weight-u-v)
        low,high = max(low,lo),min(high,hi)
    return low,high


@lru_cache(None)
def options(n):
    """Allocate n indistinguishable histories to four distinct B programs."""
    return tuple((sum(i&1 for i in v),sum(i>>1 for i in v))
                 for v in combinations_with_replacement(range(4),n))


def census(n,i,j):
    # Partition on A's two marginal counts. Every matched table belongs to one arm.
    tables = 0
    groups = {}
    for both in range(max(0,i+j-n),min(i,j)+1):
        signal = 1<<(i+j-2*both)
        for a,b,c,d in product(*(options(count) for count in (n-i-j+both,i-both,j-both,both))):
            tables += 1
            key = tuple((w+x+y+z,x+z,y+z) for w,x,y,z in zip(a,b,c,d))
            groups[key] = groups.get(key,0)|signal
    flags = []
    hist = Counter()
    tighten = 0
    for cols,bits in groups.items():
        lo,hi = limits(n,i,j,cols)
        if bits!=sum(1<<p for p in range(lo,hi+1,2)):
            flags.append("endpoints")
            break
        hist[hi-lo] += 1
        tighten += (lo,hi)!=limits(n,i,j,[])
    return dict(flags=flags,tables=tables,records=len(groups),unique=hist[0],narrower=tighten)


def programs(a,b):
    """Independent optimization over five-bit tables. Three unequal reference settings."""
    from scipy.optimize import linprog
    import numpy as np
    words = np.array(list(product(range(2),repeat=5)),dtype=int)
    u,v,*ref = words.T
    weights = np.array([(((k+1)*(a+3)+b)**2+k*b+7)%(a+b+5)
                        if (k+2*b)%(a+2) else 0 for k in range(len(words))])
    if not weights.any():
        weights[0] = 1
    n = int(sum(weights))
    rows = [np.ones(len(u),dtype=int),u,v]
    for w in ref:
        rows.extend([w,u*w,v*w])
    mat = np.array(rows)
    data = mat@weights
    _,i,j,*rest = map(int,data)
    endpoints = limits(n,i,j,list(zip(*[iter(rest)]*3)))
    flags = []
    residual = 0.
    for sign,edge in zip((1,-1),endpoints):
        opt = linprog(sign*(u^v),A_eq=mat,b_eq=data,method="highs")
        if not opt.success:
            raise ValueError(opt.message)
        residual = max(residual,abs(float(opt.fun)*sign-edge),float(max(abs(mat@opt.x-data))))
    if residual>1e-8:
        flags.append("optimization")
    return dict(flags=flags,mass=n,limits=list(endpoints),residual=residual)
