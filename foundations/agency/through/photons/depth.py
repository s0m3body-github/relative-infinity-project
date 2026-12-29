"""Exact controls for obscuring input entropy with an arbitrary observation limit."""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod


def circuit(r,parity):
    base = (1 << (2*r))-1
    common = [base^(2 << (2*i)) for i in range(r)]
    return common+[sum(1 << (2*i+side) for i,side in enumerate(sides))
                   for sides in product((0,1), repeat=r) if sum(sides)%2==parity]


def profile(n, accepted, t, named):
    """Pattern of the named columns and the multiset of all remaining columns."""
    others = [j for j in range(n) if j not in named]
    pairs = Counter()
    for words in product(accepted,repeat=t):
        cols = [sum(((v>>i)&1)<<k for k,v in enumerate(words)) for i in range(n)]
        pairs[tuple(cols[i] for i in named),tuple(sorted(cols[i] for i in others))] += 1
    return pairs


def histogram(r,table):
    """Subset transform on an actual 2^(2r)-entry truth table, including rejections."""
    import numpy as np
    v = np.zeros(4**r,dtype=np.int64)
    v[table] = 1
    for j in range(2*r):
        view = v.reshape(-1,2,1<<j)
        view[:,0] += view[:,1]
        view[:,1] *= 2
    return Counter(map(int,v))


def moment(hist,r,t):
    return Fraction(sum(n**t*freq for n,freq in hist.items()),4**(r*(1+t)))


def entropy_gap(a,b,r):
    # Histograms have denominators 4^r. Equality and sign follow analytically.
    with localcontext() as ctx:
        ctx.prec = 100
        k = Decimal(4**r)
        def term(j):
            return j*(k.ln()-j.ln()) if j else 0
        return float(sum((a[i]-b[i])*(term(Decimal(i))+term(k-i)) for i in a.keys()|b.keys())
                     / (k*k*Decimal(2).ln()))


def family(r):
    a,b = [circuit(r,j) for j in (0,1)]
    h,g = [histogram(r,t) for t in (a,b)]
    flags = []
    matches = 0
    if r<=4:
        for t in range(1,r+1):
            for l in range(0,r+1-t):
                for named in combinations(range(2*r),l):
                    if profile(2*r,a,t,named)!=profile(2*r,b,t,named):
                        flags.append("profile")
                    matches += 1
    t = r+1
    if any(moment(h,r,i)!=moment(g,r,i) for i in range(t)):
        flags.append("moments")
    gap = moment(h,r,t)-moment(g,r,t)
    if gap!=Fraction(factorial(t),2**(r*(r+3))):
        flags.append("first")
    def mass(counts,j):
        k = 4**r
        return Fraction(comb(t,j)*sum(v*n**j*(k-n)**(t-j) for n,v in counts.items()),k**(t+1))
    tv = sum(abs(mass(h,j)-mass(g,j)) for j in range(t+1))/2
    bits = entropy_gap(h,g,r)
    if tv!=2**r*gap or (-1)**r*bits<=0:
        flags.append("separation")
    return dict(flags=flags,readings=t,pixels=2*r,gap=str(gap),tv=str(tv),bits=bits,
                profiles=matches,entries=4**r)


def signature(accepted):
    """Direct enumeration of all stored/fresh pairs. No subset transform."""
    layers = tuple(sum(x.bit_count()==k for x in accepted) for k in range(5))
    counts = [sum((s|f) in accepted for f in range(16)) for s in range(16)]
    return (layers,sum(n*n for n in counts),sum(n**3 for n in counts),
            prod(n**n*(16-n)**(16-n) for n in counts))


def exhaust(i,j):
    masks = [sum(1<<x for x in range(16) if x.bit_count()==k) for k in (1,2)]
    sets = [defaultdict(set),defaultdict(set)]
    scanned = 0
    for u in range(65536):
        if (u&masks[0]).bit_count()!=i or (u&masks[1]).bit_count()!=j:
            continue
        row = signature({x for x in range(16) if (u>>x)&1})
        for depth,groups in enumerate(sets,2):
            groups[row[:depth]].add(row[-1])
        scanned += 1
    return dict(flags=[],maps=scanned,profiles=list(map(len,sets)),
                ambiguous=[sum(len(u)>1 for u in groups.values()) for groups in sets])
