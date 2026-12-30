"""One shared Bell partner, many requested settings. Only a classical outcome is copied."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, hypot, sqrt, fsum
from .learn import predict, respond
from ..twins.core import vertices, summary

PARTS = [str(n) for n in range(2,65)]
BITS = (0, 1)


def game(a, b):
    return sqrt(8)*hypot(a,b)/(a+b)


def independent(n):
    return fsum(comb(n,k)*game(n-k,k) for k in range(n+1))/2**n


def exhaust(a,b):
    # At Bob's orthogonal axes the two projections give a Euclidean norm.
    best = max(sum(word[:a])**2 + sum(word[a:])**2
               for word in product((-1,1), repeat=a+b))
    if best != a*a+b*b:
        raise ArithmeticError("response vector")
    return 2**(a+b)


def broadcast(n):
    # Evaluate an actual measurement at the common instrument, then the local latch.
    scores = [0.]*n
    for requests in product(BITS,repeat=n):
        a,b = requests.count(0), requests.count(1)
        for y in BITS:
            corr = (a+(-1)**y*b)/(sqrt(2)*hypot(a,b))
            for bit, partner in product(BITS,repeat=2):
                prob = (1+(-1)**(bit^partner)*corr)/(4*2*2**n)
                # By linearity one can sum the local marks for each reader separately.
                for p,c,j,k in product(BITS,repeat=4):
                    right = partner ^ k
                    action, done = respond((p,),0,c,bit^j)
                    if not done:
                        raise ArithmeticError("task")
                    for i,x in enumerate(requests):
                        scores[i] += prob*(-1)**(action^right^p^c^j^k^(x&y))/4
    error = max(abs(v-independent(n)) for v in scores)
    if error > 2e-10:
        raise ArithmeticError("broadcast law")
    return dict(score=scores[0], error=error)


def compatible(q, r):
    # Two no-signalling binary pairs. Can the two left actions have a common marginal
    # independent of Y for every pair of requests and the same right output?
    for x,z in product(BITS,repeat=2):
        low, high = 0., 1.
        for y in BITS:
            ll = hh = 0.
            for b in BITS:
                left = [q[8*x+4*y+2*i+b] for i in BITS]
                other = [r[8*z+4*y+2*i+b] for i in BITS]
                mass = sum(left)
                if mass != sum(other):
                    return False
                ll += max(0.,left[1]+other[1]-mass)
                hh += min(left[1],other[1])
            low,high = max(low,ll), min(high,hh)
        if low>high:
            return False
    return True


def separate():
    pairs = list(product(vertices(), repeat=2))
    good = [summary(q)[0]+summary(r)[0] for q,r in pairs if compatible(q,r)]
    if max(good) != 4:
        raise ArithmeticError("isolated limit")
    return dict(pairs=len(pairs), compatible=len(good), max_sum=max(good))


@lru_cache(None)
def quality():
    return 1-2*predict(32,4,8)["active"]


def triple(n, law):
    # law on minority count, with both orientations equally likely. Ordered triples.
    return tuple(sum(w*F(comb(j,t)*comb(n-j,3-t), 2*comb(n,3)*comb(3,t))
                     for i,w in law for j in (i,n-i)) for t in range(4))


def compare(n, low, high):
    same = triple(n,low)
    if same != triple(n,high) or sum(comb(3,t)*v for t,v in enumerate(same)) != 1:
        raise ArithmeticError("different request laws")
    a,b = (fsum(float(w)*game(n-i,i) for i,w in law) for law in (low,high))
    return dict(n=n, low=a, high=b, low_noisy=a*float(quality()), high_noisy=b*float(quality()),
                low_law=[[i,str(w)] for i,w in low], high_law=[[i,str(w)] for i,w in high],
                triple=list(map(str,same)))


def eight():
    return compare(8, [(0,F(7,12)),(4,F(5,12))], [(0,F(1,21)),(1,F(20,21))])


def search(n):
    # Match the mean squared imbalance. Test 999 points with rational weights.
    if n < 3:
        return None
    d = [F((n-2*i)**2,n*n) for i in range(n//2+1)]
    best = None
    for j in range(1,1000):
        m = F(j,1000)
        if m < d[-1]:
            continue
        i = next(i for i in range(len(d)-1) if m >= d[i+1])
        w = (m-d[i+1])/(d[i]-d[i+1])
        v = (m-d[-1])/(1-d[-1])
        a = float(quality())*(float(v)*game(n,0)+float(1-v)*game(n-n//2,n//2))
        b = float(quality())*(float(w)*game(n-i,i)+float(1-w)*game(n-i-1,i+1))
        gap = min(2.5-a,b-2.5)
        if gap>1e-10 and (best is None or gap > best["gap"]):
            best = dict(gap=gap, moment=str(m), **compare(n,[(0,v),(n//2,1-v)],[(i,w),(i+1,1-w)]))
    return best


def trial(part):
    n = int(part)
    worst = 0.
    for a in range(n+1):
        for j in range(101):
            t = j/100
            score = 2*(hypot(a*sqrt(t),(n-a)*sqrt(1-t))+
                       hypot((n-a)*sqrt(t),a*sqrt(1-t)))/n
            worst = max(worst, score-game(a,n-a))
    if worst>1e-12:
        raise ArithmeticError("angle")
    def record(a):
        return dict(quantum=game(a,n-a), conditional_ns=4*max(a,n-a)/n,
                    setting_leak=4., noisy=game(a,n-a)*float(quality()))
    return dict(n=n, independent=independent(n), noisy=independent(n)*float(quality()),
                common=record(n), dissenter=record(n-1), closest_split=record(n//2),
                search=search(n), excess=worst,
                broadcast=broadcast(n) if n<=10 else None,
                words=sum(exhaust(a,n-a) for a in range(n+1)) if n<=14 else 0)


def review(rows):
    examples = [rows[p]["search"] for p in PARTS if rows[p]["search"]]
    return dict(flags=[], separated=separate(), eight=eight(), first=examples[0] if examples else None,
                best=max(examples,key=lambda r:r["gap"],default=None),
                words=sum(r["words"] for r in rows.values()),
                deviation=max(r["excess"] for r in rows.values()),
                broadcast=max(r["broadcast"]["error"] for r in rows.values() if r["broadcast"]))
