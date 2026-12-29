"""Erase the receipt before writing the question, or erase just after routing it."""
from fractions import Fraction as F
from itertools import product

from ..odds.finance import outcomes, terminal, sum_front, gap, scale
from .price import DEN, game, last, payments
from .questions import union
from .station import BASE, LOCK, SELECT, returns

START = (7,1)
CUTS = ("full","bit","blank","tag","bare")


def compress(record,code):
    return tuple(tuple(sum(pair[i] for pair,t in zip(record,code) if t==j)
                       for i in (0,1)) for j in sorted(set(code)))


def as_channel(b,record,labels):
    return tuple(tuple(sum(pair[i]*returns(b,k)[o][i] for pair,k in zip(record,labels))
                       for i in (0,1)) for o in range(3))


def cuts(z,first,labels,b,trust):
    record = returns(b,first)
    plans = {k:last(z,k,1,0,trust,b) for k in payments(z,labels,1)}
    def choose(row,keys):
        return sum_front(scale(union(plans[k] for k in keys),x,y) for x,y in row)
    def commit(row):
        return union(choose(row,keys) for keys in (("-",),tuple(plans)[1:]) if keys)
    full = commit(record)
    if first=="-":
        return (full,)*len(CUTS)
    bits = union(commit(compress(record,(0,i,j))) for i,j in product((0,1),repeat=2))
    empty = commit(((BASE,BASE),))
    tag = [empty]
    bare = [empty]
    if z[0]>1:
        prior = sum_front(scale(terminal(v,0,trust),r,r) for v,r in outcomes(z,1))
        for route in product(labels,repeat=3):
            # Knowing the actual chosen setting reveals the corresponding cell of the record.
            tag.append(sum_front(scale(plans[k],x,y)
                                 for k,(x,y) in zip(sorted(set(route)),compress(record,route))))
            # Without the setting only the final sign/silence survives, plus payment status.
            bare.append(sum_front(scale(prior,x,y) for x,y in as_channel(b,record,route)))
    return full,bits,empty,union(tag),union(bare)


def menus(b,trust,labels):
    options = []
    for first in payments(START,labels,1):
        branches = [(r,cuts(z,first,labels,b,trust)) for z,r in outcomes(START,int(first!="-"))]
        options.append([sum_front(scale(curves[i],r,r) for r,curves in branches)
                        for i in range(len(CUTS))])
    result = {k:union(x) for k,x in zip(CUTS,zip(*options))}
    _,pooled,_,check = game(START,1,0,trust,b,labels)
    if result["full"]!=check:
        raise ArithmeticError("unrestricted feedback")
    result["open"] = pooled
    return result


def scores(b,trust):
    skip = game(START,1,0,trust,b,"")[0]
    oracle = skip[0][0],skip[-1][1]
    selector,locked,equal = [menus(b,trust,l) for l in (SELECT,LOCK,"E")]
    fixed = {k:union((equal[k],locked[k])) for k in equal}
    results = {}
    for name,g in (("locked",locked),("selector",selector),("fixed",fixed)):
        z = {k:F(gap(x,oracle),DEN) for k,x in g.items()}
        if not (z["full"]<=z["tag"]<=z["bare"]<=z["blank"] and
                z["full"]<=z["bit"]<=z["blank"] and z["full"]<=z["open"]<=z["blank"]):
            raise ArithmeticError("retention")
        if name=="selector" and z["bit"]>z["tag"]:
            raise ArithmeticError("binary setting")
        results[name] = z
    return results
