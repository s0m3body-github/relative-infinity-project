"""Install two-slot programs, propagate them from physical tickets, then disturb routing."""
import json
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from ..receipts.bridge import ADMIT, BENEFIT, H, STATION, transit
from ..receipts.use import menu, replay
from ..odds.finance import SCALE, outcomes, encoded
from .price import payments, game, DEN
from .station import BASE, SELECT, LOCK, INPUT, returns, tickets, observed


DATA = json.loads(Path(__file__).with_name("probeprice.json").read_text())["results"]
GROUPS = {"":(SELECT,), "lock_":(LOCK,), "fixed_":("E",LOCK)}
GATES = ADMIT**2*BENEFIT


@lru_cache(None)
def read(b,k,i):
    if k=="-":
        return (F(1),)
    bits = (1,-1,-1,1) if k=="E" else (1,-1,-1,-1)
    x = observed(bits,INPUT[k],tickets(H,b,False))
    if x != observed(bits,INPUT[k],tickets(H,b,True)):
        raise ArithmeticError("preset")
    return 1-STATION,STATION*(1-x[i]),STATION*x[i]


def combine(x,y,t):
    return tuple((1-t)*u+t*v for u,v in zip(x,y))


def score(row,q):
    return (1-q)*row[0]+q*row[1]


def best(options,q,side):
    return max(options,key=lambda r:((q.denominator-q.numerator)*r[0]+q.numerator*r[1],r[side]))


@lru_cache(None)
def actions(a,copy,trust):
    return tuple((encoded(x,SCALE),encoded(y,SCALE),rule) for x,y,_,_,rule in menu(a,1,H,copy,trust))


@lru_cache(None)
def finish(v,copy,trust,q,side,u,w):
    return best(((x*u,y*w,r) for x,y,r in actions(v,copy,trust)),q,side)


@lru_cache(None)
def continue_at(a,fee,copy,trust,b,side,q,first,second):
    # Both signs remain available for inference even when the router is disconnected.
    choices = []
    for u,v in returns(b,first):
        x = y = 0
        for z,r in outcomes(a,fee*int(second!="-")):
            for i,j in returns(b,second):
                low,high,_ = finish(z,copy,trust,q,side,u*i,v*j)
                x += r*low
                y += r*high
        choices.append((x,y,second))
    return choices


def together(rows):
    return sum(z[0] for z in rows),sum(z[1] for z in rows),"".join(z[2] for z in rows)


def install(args,hardware,q,side,adapt):
    a,fee,copy,trust,b = args
    options = []
    for labels in hardware:
        for first in payments(a,labels,fee):
            routes = {}
            x = y = 0
            for z,m in outcomes(a,fee*int(first!="-")):
                options2 = [continue_at(z,fee,copy,trust,b,side,q,first,k)
                            for k in payments(z,labels,fee)]
                candidates = [together(rows) for rows in options2]
                if adapt and len(options2)>1:
                    # No previous symbol reaches the decision to incur the second debit.
                    candidates.append(together([best(col,q,side) for col in zip(*options2[1:])]))
                u,v,seq = best(candidates,q,side)
                routes[z] = seq
                x += m*u
                y += m*v
            options.append((x,y,(labels,first,routes,side)))
    x,y,program = best(options,q,side)
    return (F(x,DEN),F(y,DEN)),program


def forward(args,program,q,world,mode):
    a,fee,copy,trust,b = args
    labels,first,routes,side = program
    initial = read(b,first,world)
    replacement = combine(read(b,first,0),read(b,first,1),q)
    budget = fee*int(first!="-")
    credit = life = arrival = F(0)
    kinds = dict.fromkeys("-EDMU",F(0))
    for z,m in transit(a,budget).items():
        route = routes[z]
        if "-" in route and set(route)!={"-"} or set(route)-set("-"+labels):
            raise ArithmeticError("unavailable routing")
        for i,r in enumerate(initial):
            marginal = replacement if mode=="match" else initial
            routing = {route[i]:F(1)} if mode=="intact" else {
                choice:sum(mass for k,mass in zip(route,marginal) if k==choice)
                for choice in set(route)}
            for second,w in routing.items():
                kinds[second] += m*r*w
                for state,h in transit(z,fee*int(second!="-")).items():
                    for j,s in enumerate(read(b,second,world)):
                        # The terminal program can read only local symbols, question and reserves.
                        u,v = returns(b,first)[i]
                        l,t = returns(b,second)[j]
                        rule = finish(state,copy,trust,q,side,u*l,v*t)[2]
                        row = replay(state,1,H,trust,rule)
                        mass = m*r*w*h*s
                        credit += mass*row[world]
                        life += mass*row[2]
                        arrival += mass
    return (credit,life,1-arrival,*kinds.values())


def evaluation(args,program,q,payoff):
    rows = {mode:tuple(forward(args,program,q,i,mode) for i in (0,1))
            for mode in ("intact","match","within")}
    if tuple(x[0] for x in rows["intact"])!=payoff:
        raise ArithmeticError("intact replay")
    avg = {name:combine(*v,q) for name,v in rows.items()}
    for mode in ("match","within"):
        if avg["intact"][2:]!=avg[mode][2:]:
            raise ArithmeticError("changed physical exposure")
    return dict(program=program,conditionally=rows["intact"],mean=avg)


def prepare(k,t):
    fee,e,m = map(int,t)
    copy,trust = map(int,k[2:])
    args = (e,m),fee,copy,trust,F(int(k[:2]),16)
    return args,DATA[k]["records"][t]


def window(inequalities):
    """Intersection of strict affine inequalities at parameter zero and one."""
    lo,hi = F(0),F(1)
    for x,y in inequalities:
        if max(x,y)<=0:
            return None
        if x<=0:
            lo = max(lo,x/(x-y))
        if y<=0:
            hi = min(hi,x/(x-y))
    return (lo,hi) if lo<hi else None


def execute(args,hardware,q,adapt,loss):
    pair = [install(args,hardware,q,i,adapt) for i in (0,1)]
    (x,y),(u,v) = [p for p,program in pair]
    a,fee,copy,trust,b = args
    base = game(a,fee,copy,trust,b,"")[0]
    oracles = F(base[0][0],DEN),F(base[-1][1],DEN)
    w = (oracles[1]-oracles[0]+x-y)/(x-u+v-y) if x-u+v-y else F(0)
    if not (0<=w<=1 and combine((x,y),(u,v),w)==tuple(r-loss for r in oracles)):
        raise ArithmeticError("birth lottery")
    records = [evaluation(args,pg,q,ab) for ab,pg in pair]
    actual = [combine(*(item["conditionally"][k] for item in records),w) for k in range(2)]
    return dict(rules=records,weight=w,payoffs=((x,y),(u,v)),actual=actual,oracle=oracles,
                mean={m:combine(*(z["mean"][m] for z in records),w) for m in records[0]["mean"]})


def compare(k,t,prefix):
    args,z = prepare(k,t)
    hardware = GROUPS[prefix]
    q = F(z[prefix+"free_q"])
    loss,limit = (F(z[prefix+i]) for i in ("free","pool"))
    data = execute(args,hardware,q,True,loss)
    rival = execute(args,hardware,F(z[prefix+"pool_q"]),False,limit)
    weights = window((x-r+limit,y-r+limit) for (x,y),r in zip(zip(*data["payoffs"]),data["oracle"]))
    if not weights:
        raise ArithmeticError("no strict interval")
    # At the active design prevalence the best disconnected rule can retune.
    frozen = install(args,hardware,q,0,False)[0]
    intact,matched = [data["mean"][m][0] for m in ("intact","match")]
    if not matched<=score(frozen,q)<=intact:
        raise ArithmeticError("retuned controller")
    w = data["weight"]
    least = None
    for j in range(1,128):
        denominator = 1<<j
        n = int(weights[0]*denominator)+1
        if F(n,denominator)<weights[1]:
            least = j,n
            break
    survival = [x[1]-y[1] for x,y in zip(data["actual"],rival["actual"])]
    return dict(gain=limit-loss,birth=GATES*(limit-loss),display=float(GATES*(limit-loss)),
                survival=survival,weight=w,tolerance=weights,bits=least,cut_loss=intact-matched,
                disconnected=score(frozen,q),linked=data,open=rival)


def deterministic(k,t):
    args,z = prepare(k,t)
    q = F(z["pool_q"])
    a,fee,copy,trust,b = args
    points = game(a,fee,copy,trust,b,SELECT)[1]
    ab,pg = install(args,(LOCK,),q,0,True)
    lohi = window((ab[0]-F(x,DEN),ab[1]-F(y,DEN)) for x,y in points)
    record = evaluation(args,pg,q,ab)
    rival = max(score(row,q) for row in points)/DEN
    intact,matched = [record["mean"][m][0] for m in ("intact","match")]
    if not (lohi and lohi[0]<q<lohi[1] and matched<=rival<intact):
        raise ArithmeticError("fixed physical gate")
    return dict(q=q,window=lohi,active=record,reference=rival,birth=GATES*(intact-rival),
                display=float(GATES*(intact-rival)),cost=intact-matched)
