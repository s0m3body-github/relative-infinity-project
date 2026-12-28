"""Exhaust the return alphabet of the two-pass pre-gate connection."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm

from ..retention import loan
from ..retention.flight import population, terminal
from .world import age


@lru_cache(None)
def source(path,v,sign,b):
    # Terminal polarity, retained challenge, physical symbol (closed, open 0, open 1).
    raw = Counter()
    dist = age(b,path.t+1+path.distance,path.retention)
    for r,f,g,d,t,opened in product(loan.BITS,repeat=6):
        w = (1+v*(1-2*d))*dist[t]*(1+6*opened)/128
        if w:
            send = (r^f^sign)^(g^sign^d)
            letter = 0 if not opened else 1+(send^t)
            raw[b^f^g,r,letter] += w
    return raw


@lru_cache(None)
def action(i,j):
    # Empty cells can wait. Test each of the 327 programs.
    rates = loan.totals(3,5)
    if rates!=loan.totals(3,6):
        raise ArithmeticError("maintenance")
    return max((i*x+j*y,-u) for u,(x,y) in enumerate(rates))


def codes(raw,k):
    scale = lcm(*(w.denominator for w in raw.values()))
    scores = {}
    for code in product(range(k),repeat=3):
        mass = [[0,0] for _ in range(2*k)]
        for (b,r,letter),w in raw.items():
            mass[k*r+code[letter]][b] += int(scale*w)
        tactics = [action(*row) for row in mass]
        scores[code] = (sum(x for x,_ in tactics),sum(max(row) for row in mass),
                        tuple(-j for _,j in tactics))
    best = max(scores,key=lambda c:scores[c][:2])
    live,guess,rules = scores[best]
    if guess!=max(s[1] for s in scores.values()) or len(set(rules))>3:
        raise ArithmeticError("incompatible decoder")
    return dict(k=k,count=len(scores),code=best,rules=rules,
                live=F(live,scale*loan.D),guess=F(guess,scale),
                attain=[c for c,s in scores.items() if s[0]==live])


def decide(z,path,readings,double):
    # One line out, a payload and optional extra flag on the way home.
    risk = double and readings["k"]==3
    live = readings["live"]*path.s**((2+risk)*path.distance)
    n,d = live.numerator,live.denominator
    rows = loan.incoming(z)
    total = sum(sum(w[:2]) for w in rows.values())
    top = None
    for code in loan.ENCODERS:
        sectors = []
        for a in loan.BITS:
            bank = loan.cells(rows,a,code,path.p)
            options = {}
            for i,j in product(range(6),repeat=2):
                if i>=j:
                    continue
                w = tuple(map(sum,zip(bank[i],bank[j])))
                goal,_,index = loan.action(4,w)
                options[i,j] = max((goal*d,0,index),(sum(w[2:])*n*loan.D,-sum(w[:2]),-1))
            def grade(match):
                return tuple(map(sum,zip(*(options[e][:2] for e in match))))
            pairs = max(loan.PAIRS,key=grade)
            sectors.append((grade(pairs),pairs,[options[u][2] for u in pairs]))
        rank = tuple(map(sum,zip(*(s[0] for s in sectors))))
        if top is None or rank>top[0]:
            top = rank,code,sectors
    (goal,cost),code,sectors = top
    scale = total*path.p.denominator
    return dict(code=code,maps=[v[1] for v in sectors],selection=[v[2] for v in sectors],
                paid=F(-cost,scale),score=F(goal,16*loan.D*scale*d),trip=live,reader=readings)


def run(w,z,path,v,sign,m,double):
    # Independent finite path and controller replay, including incomplete trips.
    reader = w["reader"]
    flag = reader["k"]==3
    live,fuel = F(1),F(0)
    for _ in range(path.distance):
        fuel += live
        live *= path.s
    touch = live
    for _ in range(path.distance):
        fuel += (1+flag)*live
        live *= path.s
        if flag and double:
            live *= path.s
    table = loan.permutation(w)
    if sorted(table)!=list(range(12)):
        raise ArithmeticError("arrival")
    dec = sorted(set(reader["rules"]))
    marks = [dec.index(rule) for rule in reader["rules"]]
    groups,den = population(z)
    total = sum(groups.values())
    paid = F(0)
    final = Counter()
    flips = age(0,path.t,F(7,8))
    for (a0,b,a,r,y),n in groups.items():
        for flip in loan.BITS:
            mass = F(n,total)*flips[flip]
            slot = w["code"][2*r+y]^flip
            packed = table[2*slot+a]
            cell,answer = packed//4,(packed//2)%2
            rule = w["selection"][answer][cell]
            if rule>=0:
                final[a0,b,answer,4,rule] += mass
                continue
            paid += mass
            for (new,challenge,letter),prob in source(path,v,sign,b).items():
                symbol = reader["code"][letter]
                mark = marks[reader["k"]*challenge+symbol]
                final[a0,new,answer,3,dec[mark]] += mass*live*prob
    lost = paid*(1-live)
    if sum(final.values())+lost!=1:
        raise ArithmeticError("incorrect accounting")
    event = F(total,den)
    goal = bill = alive = F(0)
    for (k,b,a,e,u),mass in final.items():
        survivors,charge = terminal(u,b,e,m)
        goal += mass*survivors*(15 if k==a else 1)/(16*loan.D)
        alive += mass*survivors/loan.D
        bill += mass*charge/loan.D
    return dict(score=goal,paid=paid,alive=alive,lost=lost,births=event*goal,contacts=paid*touch,
                body_per_birth=4+event*(paid+bill),fuel_per_birth=F(137,128)*path.distance+event*paid*fuel)
