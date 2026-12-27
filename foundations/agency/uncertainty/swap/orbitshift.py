"""Ring correlation, local delivery and classification under unknown time slip."""
from functools import lru_cache


def rotate(x,m,k):
    return ((x<<k)&((1<<m)-1)) | (x>>(m-k))


def permute(x,p):
    return sum(((x>>i)&1)<<dest for i,dest in enumerate(p))


def compile_line(p):
    """Odd-even transposition compiled in advance using destination labels."""
    positions = list(p)
    gates = []
    for t in range(len(p)):
        row = []
        for i in range(t%2,len(p)-1,2):
            if positions[i]>positions[i+1]:
                positions[i],positions[i+1] = positions[i+1],positions[i]
                row.append(i)
        gates.append(tuple(row))
    if positions!=list(range(len(p))):
        raise ValueError("invalid permutation")
    return tuple(gates)


def route(x,gates):
    for layer in gates:
        for i in layer:
            if ((x>>i)^(x>>(i+1)))&1:
                x ^= 3<<i
    return x


def classify(before,after,p,faults=0):
    """Compare only the recorded patterns. None includes unsupported records."""
    support = set()
    for i in range(len(p)):
        first = rotate(before,len(p),i)
        if (first^after).bit_count()<=faults:
            support.add(0)
        if (permute(first,p)^after).bit_count()<=faults:
            support.add(1)
    return support.pop() if len(support)==1 else None


@lru_cache(None)
def representatives(m):
    return tuple(min(rotate(x,m,k) for k in range(m)) for x in range(1<<m))


def blind(p):
    # For uniform initial words and offsets this counts twice the optimal
    # error in units of 2**-m, including non-full orbits.
    names = representatives(len(p))
    images = [0]
    for j in p:
        images += [x | 1<<j for x in images]
    return sum(names[x]==names[y] for x,y in enumerate(images))


def one_orbit(m):
    """Find a wiring taking the nonzero positions through one cycle."""
    for a in range(2,m):
        p = tuple(i*a%m for i in range(m))
        if len(set(p))!=m:
            continue
        z = 1
        visited = set()
        while z not in visited:
            visited.add(z)
            z = p[z]
        if len(visited)==m-1:
            return p
    raise ValueError("no wiring of this form")


def gap(x,y,m):
    return min((x^rotate(y,m,i)).bit_count() for i in range(m))
