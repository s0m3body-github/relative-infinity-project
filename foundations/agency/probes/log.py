"""Distinguish the actual pulse controls from an equivalent statistical question."""
from fractions import Fraction as F
from itertools import product

from ..odds.finance import outcomes, terminal, sum_front, gap, scale
from .price import DEN, game, last, payments
from .memory import START, cuts, compress
from .questions import union
from .station import BASE, LOCK, STATION, H, WORDS, observed, tickets, returns


def flips(b,k):
    s,x,y = returns(b,"E")
    return (s,y,x) if k else (s,x,y)


def verify(b):
    for bits,labels in (((1,-1,-1,1),"EEEE"), ((1,-1,-1,-1),"UMMD")):
        for xy,label in zip(WORDS,labels):
            v = observed(bits,xy,tickets(H,b,True))
            row = returns(b,label) if label!="E" else flips(b,xy[0]!=xy[1])
            if row[-1]!=tuple(z*STATION*BASE for z in v):
                raise ArithmeticError("raw label")
    return True


def parity(z,b,trust):
    record = returns(b,"E")
    curve = last(z,"E",1,0,trust,b)
    # (++), (+-), (--) leave three distinct records, and one known reversal.
    exact = sum_front(scale(curve,x,y) for x,y in record)
    label = scale(curve,BASE,BASE)
    prior = sum_front(scale(terminal(q,0,trust),r,r) for q,r in outcomes(z,1))
    choices = []
    for polarity in product((0,1),repeat=3):
        data = [tuple(sum(pair[k]*flips(b,p)[j][k] for pair,p in zip(record,polarity))
                      for k in (0,1)) for j in range(3)]
        choices.append(sum_front(scale(prior,x,y) for x,y in data))
    return dict(full=exact,exact=exact,label=label,bare=union(choices),blank=label)


def node(z,b,trust,first,hardware):
    full,_,empty,label,bare = cuts(z,first,hardware,b,trust)
    exact = label
    if first!="-" and z[0]>1:
        if hardware=="E":
            forced = parity(z,b,trust)
            bare = union((bare,forced["bare"]))
            exact = union((label,forced["exact"]))
        else:
            record = returns(b,first)
            # M has two different physical realizations, D and U have one each.
            gates = dict(zip("UmMD","UMMD"))
            curves = {k:last(z,v,1,0,trust,b) for k,v in gates.items()}
            values = [empty]
            for plan in product(gates,repeat=3):
                values.append(sum_front(scale(curves[key],x,y)
                              for key,(x,y) in zip(sorted(set(plan)),compress(record,plan))))
            exact = union(values)
    return dict(full=full,exact=exact,label=label,bare=bare,blank=empty)


def hardware_menu(b,trust,hardware,both=False):
    candidates = []
    for first in ("E" if both else payments(START,hardware,1)):
        branches = [(r,parity(q,b,trust) if both else node(q,b,trust,first,hardware))
                    for q,r in outcomes(START,int(first!="-"))]
        candidates.append({key:sum_front(scale(options[key],r,r) for r,options in branches)
                           for key in branches[0][1]})
    return {key:union(v[key] for v in candidates) for key in candidates[0]}


def assay(b,trust):
    verify(b)
    prior = game(START,1,0,trust,b,"")[0]
    target = prior[0][0],prior[-1][1]
    equal = hardware_menu(b,trust,"E")
    locked = hardware_menu(b,trust,LOCK)
    fixed = {name:union((equal[name],locked[name])) for name in equal}
    report = {}
    for family,menu in (("locked",locked),("equal",equal),("fixed",fixed),
                        ("both",hardware_menu(b,trust,"E",True))):
        z = {name:F(gap(row,target),DEN) for name,row in menu.items()}
        if not (z["full"]<=z["exact"]<=z["label"]<=z["blank"] and
                z["exact"]<=z["bare"]<=z["blank"]):
            raise ArithmeticError("access order")
        if family=="both" and menu["full"]!=menu["exact"]:
            raise ArithmeticError("pulse storage")
        report[family] = z
    return report
