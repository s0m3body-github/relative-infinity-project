"""Exact Bayesian comparison and a one-flight-matched disturbance with memory."""
from fractions import Fraction as F
from itertools import product
from math import comb


def masses(p):
    # Numerators in order ++,+-,-+,--. Renewal has mass z at each outcome.
    assert 0<=p<=1
    x,y = p.denominator-p.numerator,p.denominator
    z = y**90
    a = x**8*y**82
    c = x**90
    return (z+a+2*c,z+a-2*c,z-a,z-a),z


def comparison(p,n):
    (hi,low,bad,_),z = masses(p)
    neutral = z**n
    full = short = 0
    strict = []
    # Collapse the two equal-weight negative readings. Count all placements.
    for j in range(n+1):
        fail = bad**(n-j)
        mult = comb(n,j)*2**(n-j)
        short += mult*max(2**j*neutral,(hi+low)**j*fail)
        for k in range(j+1):
            full += mult*comb(j,k)*max(neutral,hi**k*low**(j-k)*fail)
        if low**j*fail<neutral<hi**j*fail:
            strict.append(j)
    assert (full>short)==bool(strict)
    return F(full,2*(4*z)**n),F(short,2*(4*z)**n),strict


def values(p,n):
    return comparison(p,n)[:2]


def weights(p,n,r=F(0)):
    # With probability r, one full pattern of local Pauli errors is used
    # on every flight. Renewed inputs are uniform even given that pattern.
    m,z = masses(p)
    for word in product(range(4),repeat=n):
        u = 1
        for b in word:
            u *= m[b]
        shared = m[word[0]]*(4*z)**(n-1) if len(set(word))==1 else 0
        alt = (1-r)*F(u,(4*z)**n)+r*F(shared,(4*z)**n)
        yield word,alt,F(1,4**n)


def locked(p,n,r):
    full = fixed = matched = total = F(0)
    bins = {}
    for word,a,b in weights(p,n,r):
        total += a
        full += max(a,b)
        key = tuple(x//2 for x in word)
        bins[key] = bins.get(key,0)+a
        fixed += a if ideal(word) else b
        matched += a if iid_choice(p,word) else b
    assert total==1
    return full/2,sum(max(a,F(1,2**n)) for a in bins.values())/2,fixed/2,matched/2


def ideal(word):
    # Frozen rule specialized to n=4, p=1/100.
    assert len(word)==4
    return all(x<2 for x in word) or word.count(0)>=3


def iid_choice(p,word):
    m,z = masses(p)
    mass = 1
    for b in word:
        mass *= m[b]
    return mass>z**len(word)


def evidence(p):
    full,coarse = values(p,1)
    a,c = (1-p)**8,(1-p)**90
    assert full==F(1,2)+max(a/4,a/8+c/4) and coarse==F(1,2)+a/4
    history = []
    for n in range(1,17):
        best,short,j = comparison(p,n)
        history.append([float(best),float(short),float(best-short),j])
    return dict(flags=[],p=str(p),history=history,
                first=next((k+1 for k,v in enumerate(history) if v[-1]),None))


def belief(p,r):
    opt,short,fixed,matched = locked(p,4,r)
    if not r:
        assert (opt,short)==values(p,4)
    assert opt>=max(short,fixed,matched)
    return dict(flags=[],p=str(p),common=str(r),joint=float(opt),short=float(short),
                frozen=float(fixed),calibrated_iid=float(matched))
