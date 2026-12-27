"""Read all impulse responses from local binary propagation on an open path."""
from math import gcd


def add(pivots, x, word=0):
    """Eliminate a row. Carry its coordinates in the physical sample basis."""
    while x:
        k = x.bit_length()-1
        if k not in pivots:
            pivots[k] = (x,word)
            return True, word
        y,label = pivots[k]
        x ^= y
        word ^= label
    return False, word


def span(rows, *, labels=False):
    base = {}
    for j,x in enumerate(rows):
        add(base,x,1<<j if labels else 0)
    return base


def advance(row):
    # Column i tracks the world's change after pulsing cell i alone.
    z = [0,*row,0]
    return [a ^ b for a,b in zip(z,z[2:])]


def measure(n):
    if n < 1:
        raise ValueError(n)
    initial = [1<<i for i in range(n)]
    steps = [initial]
    for _ in range(2*n):
        steps.append(advance(steps[-1]))
    ranks = [len(span(row)) for row in steps[:n+1]]
    # Work from port responses alone, without the characteristic polynomial.
    local = [span(sample, labels=(i==0)) for i,sample in enumerate(zip(*steps[:n]))]
    missing = [n-len(base) for base in local]
    pairs = 0
    pair_errors = []
    for i,b in enumerate(local):
        for j in range(i):
            c = local[j]
            if n in (len(b),len(c)):
                rank = n
            else:
                union = b.copy()
                for x,_ in c.values():
                    add(union,x)
                rank = len(union)
            pairs += 1
            if rank != n+1-gcd(n+1,i+1,j+1):
                pair_errors.append([i+1,j+1,rank])
    if len(local[0]) != n:
        raise ArithmeticError("Endpoint observations fail to span the preparation")
    first = [None]*n
    for t in range(n,2*n):
        _,coefficients = add(local[0],steps[t][0])
        for j in range(n):
            if first[j] is None and (coefficients >> j) & 1:
                first[j] = t
    # Endpoint-adjacent cofactor expansion over the binary field.
    a,b = 0,1
    for _ in range(n):
        a,b = b,(b<<1)^a
    predicted = []
    last = None
    for j in range(n):
        if (b>>j)&1:
            last = j
        predicted.append(None if last is None else n+j-last)
    order = ((n+1) & -(n+1))-1
    mirror = steps[n-1] == initial[::-1]
    returned = steps[2*n-2] == initial
    checks = {
        "active": ranks == [n-min(t,order) for t in range(n+1)],
        "sites": missing == [gcd(i,n+1)-1 for i in range(1,n+1)],
        "pairs": not pair_errors,
        "erasure": first == predicted,
        "mirror": mirror == (n & (n-1) == 0),
        "repeat": returned == mirror
    }
    return dict(n=n, rank=ranks, mirror=mirror, returned=returned, missing=missing,
                pairs=pairs, pair_errors=pair_errors[:5], replacement=first,
                coefficients=[j for j in range(n+1) if b>>j&1],
                flags=[k for k,v in checks.items() if not v])
