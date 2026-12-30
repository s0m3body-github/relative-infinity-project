"""Known old signs. Exact Bayes risk with free, perfect inspections of chosen lanes."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from math import comb, sqrt, log, floor
from .learn import run_case, K

PARTS = [f"{k}-{i}" for k in K for i in range(9)]


@lru_cache(None)
def posterior(m, u, s):
    # m uninspected, u changes, s positive screens. Common denominator 8**m.
    mass = moment = 0
    for i in range(max(0, u+s-m), min(u, s)+1):
        w = comb(u, i)*comb(m-u, s-i)*7**(m-u-s+2*i)
        mass += w
        moment += i*w
    return mass, moment


def stop(m, u, s):
    mass, moment = posterior(m, u, s)
    rest = u*mass-moment
    return F(min(moment, s*mass-moment)+min(rest, (m-s)*mass-rest), mass)


@lru_cache(None)
def residual(m, u):
    return sum((posterior(m,u,s)[0]*stop(m,u,s) for s in range(m+1)), F(0))/8**m


def enumerate_risk(m, u):
    # No grouping by screen counts or permutation symmetry.
    risk = 0
    for screen in product(range(2), repeat=m):
        choices = [[0, 0] for _ in screen]
        for changed in combinations(range(m), u):
            w = 7**sum((i in changed) == s for i, s in enumerate(screen))
            for i, pair in enumerate(choices):
                pair[int(i in changed)] += w
        risk += sum(min(x) for x in choices)
    return F(risk, comb(m,u)*8**m)


@lru_cache(None)
def step(m, u, s, r, greedy):
    if u in (0, m) or m == r:
        return F(0)
    if r == 0:
        return stop(m, u, s)
    mass, t = posterior(m, u, s)
    values = []
    for pos, size, num in ((1, s, t), (0, m-s, u*mass-t)):
        if not size:
            continue
        p = F(num, size*mass)
        values.append(p*step(m-1,u-1,s-pos,r-1,greedy)
                      +(1-p)*step(m-1,u,s-pos,r-1,greedy))
        if greedy:
            break
    return min(values)


def recursive(n, k, b, greedy=False):
    return sum(posterior(n,k,s)[0]*step(n,k,s,b,greedy) for s in range(n+1))/8**n


def bound(n, k, b):
    m = n-b
    risk = sum(comb(m,u)*comb(b,k-u)*residual(m,u)
               for u in range(max(0,k-b), min(k,m)+1))/comb(n,k)
    return recursive(n,k,b), risk


def vertex(u, v, left, right):
    # Max over deterministic and odd-parity nonsignalling vertices.
    return max(F(sum(a*b for a, b in zip(
        (u*left,u*right,v*left,-v*right), (x,y,z,t))), 4)
        for x,y,z,t in product((-1,1), repeat=4))


def required(score, leak, loss):
    p0 = .5+(2.5+1.5*leak)/8
    p1 = .5+score*(1-loss)**4/8
    if p1 <= p0:
        return None
    for j in range(1, 45):
        n = 2**j
        k = floor(n*p0+sqrt(n*log(20)/2))+1
        if k <= n*p1-sqrt(n*log(10)/2):
            return dict(n=n, wins=k, p0=p0, p1=p1,
                        null_margin=k-n*p0-sqrt(n*log(20)/2),
                        power_margin=n*p1-sqrt(n*log(10)/2)-k)
    raise ArithmeticError("grid exhausted")


def result(k, b):
    best, blind = bound(32, k, b)
    greedy = recursive(32, k, b, True)
    learner = run_case(k,b)["all"]["active"]
    ceiling = lambda risk: sqrt(8)*float(1-2*risk/32)
    if best > min(greedy, blind) or learner > ceiling(best)+1e-12:
        raise ArithmeticError("perfect information")
    return dict(k=k, b=b, active=learner, blind_ceiling=ceiling(blind),
                adaptive_ceiling=ceiling(best), greedy_ceiling=ceiling(greedy),
                risk=[str(blind), str(best), str(greedy)], greed_lost=greedy > best,
                beats_blind=learner > ceiling(blind)+1e-12)


def trial(part):
    k, i = map(int, part.split("-"))
    return [result(k, b) for b in range(4*i, min(4*i+4, 33))]


def review(rows):
    full = [e for p in PARTS for e in rows[p]]
    if [(e["k"],e["b"]) for e in full] != list(product(K,range(33))):
        raise ArithmeticError("coverage")
    key = next(x for x in full if (x["k"],x["b"]) == (4,8))
    summary = {}
    for k in K:
        group = [e for e in full if e["k"] == k]
        summary[str(k)] = dict(wins=[e["b"] for e in group if e["beats_blind"]],
                               greedy_fails=[e["b"] for e in group if e["greed_lost"]])
    ns = max(vertex(u,v,a,b) for u,v in product(range(-4,5), repeat=2)
             for a,b in product(range(-1,2), repeat=2) if abs(u*v*a*b) != 16)
    if ns != F(7, 2):
        raise ArithmeticError("no signalling")
    examples = []
    for k, leak, loss in product((0,4),(0,.01,.05),(0,.005,.01,.02)):
        examples.append(dict(k=k, leak=leak, loss=loss,
                             design=required(run_case(k,8)["all"]["active"],leak,loss)))
    return dict(key=key, summary=summary, ns=str(ns), required=examples,
                pilot=sqrt(8)*.75, perfect_pilot=sqrt(8))
