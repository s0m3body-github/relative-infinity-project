"""Check the readout restrictions on the actual expansion of the spin products."""
from functools import lru_cache, reduce
from itertools import product
from operator import xor
from ..integrate import meter


def kernel(rows):
    # Return independent dependencies among rows and a rank.
    basis = {}
    zeros = []
    for i,x in enumerate(rows):
        trail = 1<<i
        while x:
            col = x.bit_length()
            if col not in basis:
                basis[col] = x,trail
                break
            before,used = basis[col]
            x ^= before
            trail ^= used
        if not x:
            zeros.append(trail)
    return len(basis),zeros


@lru_cache(None)
def supports():
    p,q,_ = meter.products()
    sites = sorted(set(p)|set(q))
    assert len(sites)==90 and sites[0]==(0,0) and p[0,0]=="Z" and q[0,0]=="X"
    critical = [k for k in sites if k in p and k in q and p[k]!=q[k]]
    assert len(critical)==8 and set(critical)==set(p)
    def bits(word):
        return tuple(sum(1<<j for j,s in enumerate(sites) if word.get(s,"I") in allowed)
                     for allowed in ("XY","ZY"))
    return bits(p),bits(q)


def checks(n,reverse=False):
    p,q = supports()
    def row(j,mid,side):
        return tuple((m<<(90*j)) ^ (s<<(90*(j+1))) ^ ((s<<(90*(j-1))) if j else 0)
                     for m,s in zip(mid,side))
    central = [(1,0),(p[0],p[1]^1)]
    if reverse:
        central = [tuple(x^y for x,y in zip(a,b)) for a,b in zip(central,(q,p))]
    return [[row(j,c,side) for j in range(n-1)] for c,side in zip(central,(p,q))]


def overlap(a,b):
    # A bit for every local anticommutation, unaffected by spectator sites.
    return (a[0]&b[1])^(a[1]&b[0])


def measure(n,reverse=False):
    u,v = checks(n,reverse)
    m = n-1
    # Fold all flights of a fixed qubit back to the same laboratory.
    def fold(x):
        val = 0
        while x:
            val ^= x&((1<<90)-1)
            x >>= 90
        return val
    for group in (u,v):
        assert all(not fold(overlap(a,b)) for a,b in product(group,repeat=2))
    critical = overlap(*supports())
    gram = []
    for a in u:
        line = 0
        for j,b in enumerate(v):
            loc = fold(overlap(a,b))
            assert loc in (0,critical)
            if loc:
                line |= 1<<j
        gram.append(line)
    rank,null = kernel(gram)
    # Gram is symmetric. Keep every u and the v products in its nullspace.
    assert all((a>>j&1)==(b>>i&1) for i,a in enumerate(gram) for j,b in enumerate(gram))
    retain = u[:]
    for combo in null:
        retain.append(tuple(reduce(xor,(b[h] for j,b in enumerate(v) if combo>>j&1),0)
                            for h in range(2)))
    assert all(not fold(overlap(a,b)) for a,b in product(retain,repeat=2))
    independent = lambda seq: kernel([x|(z<<(90*n)) for x,z in seq])[0]
    assert independent(u+v)==2*m and independent(retain)==2*m-rank
    expected = m-int(((n+1)//2)%2==0)
    return dict(flags=[] if rank==expected else ["rank"],n=n,reverse=reverse,
                rank=rank,null=[str(x) for x in null],exponent=len(retain),
                success=1.-2.**(-len(retain)-1))


def transpose(n,reverse):
    # Exhaust all products of both sets of generators. Transpose the
    # physical L factors, then Walsh transform their relative signs.
    u,v = checks(n,reverse)
    one = sum(1<<(90*j) for j in range(n))
    products = [(0,0)]
    for x,z in u+v:
        products += [(i^x,k^z) for i,k in products]
    w = [(-1)**((x&z&one).bit_count()) for x,z in products]
    size = 1
    while size<len(w):
        for start in range(0,len(w),2*size):
            for i in range(start,start+size):
                w[i],w[i+size] = w[i]+w[i+size],w[i]-w[i+size]
        size *= 2
    expected = 1<<measure(n,reverse)["exponent"]
    assert sum(w)==len(w)
    return dict(flags=[] if max(w)==expected else ["peak"],n=n,reverse=reverse,
                cells=len(w),least=min(w),peak=max(w))
