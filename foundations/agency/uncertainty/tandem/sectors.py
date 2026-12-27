"""One interface with classical flags charged as orthogonal sectors. Exact rational audit."""
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter

V = tuple(range(4))
EDGES = tuple(combinations(V,2))
TRI = tuple(combinations(V,3))
HALF = F(1,2)


def covers():
    # A singleton can always be folded into an existing block, as can
    # any duplicate or subset. Every off-diagonal is nonzero.
    types = Counter()
    for keep in product((False,True),repeat=10):
        blocks = [set(t) for t,on in zip(EDGES+TRI,keep) if on]
        if not all(any(set(e)<=b for b in blocks) for e in EDGES):
            continue
        if any(a<b for a,b in product(blocks,repeat=2)):
            continue
        size = sum(map(len,blocks))
        triangles = sum(len(b)==3 for b in blocks)
        if size<12:
            assert any(all(any(b<=t for t in options) for b in blocks)
                       for options in combinations(list(map(set,TRI)),3))
        if size<=8:
            assert size==8 and triangles==2 and len(blocks)==3
        types[size,triangles] += 1
    assert (12,0) in types and (12,4) in types
    return dict(flags=[],minimum=min(s for s,t in types),
                sizes=[[s,t,x] for (s,t),x in sorted(types.items())])


def new():
    return [[F(0) for _ in V] for _ in V]


def gram(x):
    return [[x**((i^j).bit_count()) for j in V] for i in V]


def edges(x):
    answer = []
    spare = (1-2*x-x*x)/3
    for i,j in EDGES:
        a = new()
        a[i][j] = a[j][i] = x**((i^j).bit_count())
        a[i][i] = a[j][j] = a[i][j]+spare
        answer.append(a)
    return answer


def eight(x,opposite=False):
    # Edge 01 (adjacent) or 03 (diagonal). Subtract its least symmetric
    # rank-one contribution. Split the residual via its two orthogonal pivots.
    a = gram(x)
    i,j = 0,(3 if opposite else 1)
    first = new()
    for u,v in product((i,j),repeat=2):
        first[u][v] = a[i][j]
    rest = [[a[u][v]-first[u][v] for v in V] for u in V]
    pieces = [[[rest[u][p]*rest[p][v]/rest[p][p] for v in V] for u in V] for p in (i,j)]
    for u,v in product(V,repeat=2):
        slack = rest[u][v]-sum(p[u][v] for p in pieces)
        for p in pieces:
            p[u][v] += slack/2
    return [first,*pieces]


def nine(x):
    # First decompose the three-corner restriction. Lift the fourth
    # vector using its projection on the first three and an orthogonal rest.
    blocks = []
    for i,j in combinations(range(3),2):
        a = new()
        a[i][i],a[j][j],a[i][j] = (HALF,1-x*x,x) if i==0 else (x*x,x*x,x*x)
        a[j][i] = a[i][j]
        for k in V:
            a[k][3] = a[3][k] = -x*x*a[k][0]+x*(a[k][1]+a[k][2])
        a[3][3] += (1-x*x)**2/3
        blocks.append(a)
    return blocks


def twelve(x):
    a = new()
    a[0][0] = 1-x*x
    for j in (1,2):
        a[j][0] = a[0][j] = x/2
        a[j][1] = a[j][2] = x*x/2
    return [[[a[i^b][j^b] for j in V] for i in V] for b in V]


def valid(a):
    # Positive semidefinite test via symmetric elimination, allowing exact zero pivots.
    w = [row[:] for row in a]
    for i in V:
        if w[i][i]<0:
            return False
        if w[i][i]==0:
            if any(w[i][j] for j in V[i+1:]):
                return False
            continue
        for j,k in product(V[i+1:],repeat=2):
            w[j][k] -= w[j][i]*w[i][k]/w[i][i]
    return True


def check(target,blocks):
    assert all(sum(a[i][j] for a in blocks)==target[i][j] for i,j in product(V,repeat=2))
    assert all(a[i][j]==a[j][i] for a in blocks for i,j in product(V,repeat=2))
    sizes = [sum(any(row) for row in a) for a in blocks]
    return all(map(valid,blocks)),sum(sizes),max(sizes)


def assess(x):
    assert isinstance(x,F) and 0<=x<=1
    g = gram(x)
    if x==0:
        matrices = [[[F(i==j==k) for j in V] for i in V] for k in V]
        assert check(g,matrices)==(True,4,1)
        return dict(flags=[],x=str(x),totals=[4]*4)
    assert check(g,[g])==(True,4,4)
    if x==1:
        return dict(flags=[],x=str(x),totals=[None,None,None,4])
    close = 1-x-x*x-x**3>=0
    far = 1-4*x*x-x**4>=0
    assert not far or close
    three = 3*x*x<=1
    pairs = 2*x+x*x<=1
    four = 2*x*x<=1
    # Invalid constructions also tested. The converse is proved separately.
    assert check(g,edges(x))==(pairs,12,2)
    assert check(g,eight(x))==(close,8,3)
    assert check(g,eight(x,True))==(far,8,3)
    assert check(g,nine(x))==(three,9,3)
    assert check(g,twelve(x))==(four,12,3)
    return dict(flags=[],x=str(x),near=close,far=far,
                totals=[None,12 if pairs else None,8 if close else 9 if three else 12 if four else None,4])


def boundary(j):
    # Locate each positive switch by exact dyadic bracketing.
    polynomials = (lambda x:1-2*x-x*x,lambda x:1-4*x*x-x**4,
                   lambda x:1-x-x*x-x**3,lambda x:1-3*x*x,lambda x:1-2*x*x)
    law = polynomials[j]
    l,r = F(0),F(1)
    for _ in range(90):
        m = (l+r)/2
        if law(m)>=0:
            l = m
        else:
            r = m
    assert law(l)>=0>law(r)
    return dict(flags=[],left=assess(l),right=assess(r),display=float(l))
