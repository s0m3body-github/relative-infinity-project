"""Exact worst-case identification of independent blocks using simultaneous inputs."""
from functools import lru_cache
from itertools import combinations


def subsets(indices, degree):
    return tuple(sum(1<<j for j in c)
                 for d in range(min(len(indices),degree)+1)
                 for c in combinations(indices,d))


def design(n, radius, degree):
    """Repeat the same preparation every full width. No observed output is needed."""
    if n<2 or radius<1 or degree<1:
        raise ValueError("A nontrivial line and positive promise are required")
    width = min(n,2*radius+1)
    return [sum(((v>>(j%width))&1)<<j for j in range(n))
            for v in subsets(range(width),degree)]


def neighbourhood(n, radius, i, ring):
    return [j for j in range(n) if abs(j-i)<=radius or (ring and n-abs(j-i)<=radius)]


@lru_cache(None)
def evaluation(local_size, degree):
    terms = subsets(range(local_size),degree)
    return tuple(sum(1<<i for i,t in enumerate(terms) if u&t==t)
                 for u in range(1<<local_size)),len(terms)


def rank(rows):
    basis = {}
    for z in rows:
        while z:
            p = z & -z
            if p not in basis:
                basis[p] = z
                break
            z ^= basis[p]
    return len(basis)


def enough(n,radius,degree,trials,ring=False):
    """Test whether all invisible differences depend at most on their own bit."""
    for i in range(n):
        sites = neighbourhood(n,radius,i,ring)
        rows,count = evaluation(len(sites),degree)
        def local(v):
            return sum(((v>>j)&1)<<k for k,j in enumerate(sites))
        total_null = count-rank(rows[local(v)] for v in trials)
        own_null = 2-len({(v>>i)&1 for v in trials})
        if total_null!=own_null:
            return False
    return True


@lru_cache(None)
def obstructions(degree,ring):
    """Independent enumeration by truth tables and repeated finite differences."""
    bad = set()
    for i in range(4):
        # Write the two geometries out explicitly, independently of neighbourhood().
        sites = [(i-1)%4,i,(i+1)%4] if ring else [[0,1],[0,1,2],[1,2,3],[2,3]][i]
        for table in range(1<<(1<<len(sites))):
            values = [(table>>s)&1 for s in range(1<<len(sites))]
            # Order at most d iff every (d+1)-face has even parity.
            ok = True
            for subset in combinations(range(len(sites)),degree+1):
                axes = sum(1<<j for j in subset)
                for base in range(len(values)):
                    if base&axes==0 and sum(v for a,v in enumerate(values)
                                           if a&~axes==base)%2:
                        ok = False
            if not ok:
                continue
            expanded = [values[sum(((u>>j)&1)<<k for k,j in enumerate(sites))]
                        for u in range(16)]
            if any(expanded[u]!=expanded[u & (1<<i)] for u in range(16)):
                bad.add(sum(v<<u for u,v in enumerate(expanded)))
    return sorted(bad)
