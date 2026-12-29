"""Compile fixed programs offline, then evaluate them through local physical state only."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

from ..receipts.bridge import ADMIT, BENEFIT, H, transit
from ..receipts.lottery import simple
from ..receipts.use import menu, replay
from .finance import SCALE, ROUND, M, encoded, outcomes
from .prior import marks


OLD = json.loads(Path(__file__).with_name("oddsbody.json").read_text())["results"]


def example():
    return simple(F(217,288),F(1,3))["contrast"] == F(235,18874368)


def compiler(a,n,copy,trust,q,side,blind):
    """Support at design odds. Resolve ties toward the indicated regime."""
    policy = {}

    @lru_cache(None)
    def visit(a,h,i,j):
        u = (q.denominator-q.numerator)*9**i*7**j
        v = q.numerator*10**i*6**j
        choices = []
        if h == 0:
            choices = [(encoded(x,SCALE), encoded(y,SCALE), rule)
                       for x,y,_,_,rule in menu(a,1,H,copy,trust)]
        else:
            for take in range(1+int(not blind and a[0]>1)):
                x = y = 0
                for state,r in outcomes(a,take):
                    for z,(s,t) in enumerate(M if take else ((128,128),)):
                        low, high = visit(state,h-1,i+int(z==2),j+int(z==1))
                        x += r*s*low
                        y += r*t*high
                choices.append((x,y,take))
        x,y,rule = max(choices,key=lambda z:(u*z[0]+v*z[1],z[side]))
        policy[a,h,i,j] = rule
        return x,y

    scores = visit(a,n,0,0)
    return tuple(F(x,SCALE*ROUND**n) for x in scores), policy


def forward(a,n,trust,program,past):
    """The environmental parameter affects only the mark probabilities in this replay."""
    rows = {(a,0,0,0):F(1)}
    cost = F(0)
    reached = {}
    death = F(0)
    for h in range(n,0,-1):
        next_rows = defaultdict(F)
        for (z,i,j,count), mass in rows.items():
            key = z,h,i,j
            debit = reached[key] = program[key]
            cost += mass*debit
            supply = transit(z,debit)
            death += mass*(1-sum(supply.values()))
            for state,r in supply.items():
                for obs,pair in enumerate(marks(True) if debit else ((1,1),)):
                    next_rows[state,i+int(obs==2),j+int(obs==1),count+debit] += mass*r*pair[past]
        rows = next_rows
    x = y = life = pilot = repeat = F(0)
    for (z,i,j,count), mass in rows.items():
        key = z,0,i,j
        rule = reached[key] = program[key]
        low, high, alive = replay(z,1,H,trust,rule)
        x += mass*low
        y += mass*high
        life += mass*alive
        pilot += mass*int(not isinstance(rule,str))
        repeat += mass*int(count>1)
    if sum(rows.values())+death != 1:
        raise ArithmeticError("lost birth")
    return (x,y,life,cost,pilot,death,repeat),reached


def run(a,n,copy,trust,item,blind,save):
    q = F(item["blind_q"] if blind else item["prior"])
    oracle = tuple(map(F,item["oracle"]))
    entries = [compiler(a,n,copy,trust,q,k,blind) for k in (0,1)]
    (x,y),(s,t) = [v for v,_ in entries]
    den = x-s+t-y
    alpha = (oracle[1]-oracle[0]+x-y)/den if den else F(0)
    if not 0 <= alpha <= 1:
        raise ArithmeticError("mixture")
    programs, table = [], []
    for value,program in entries:
        rows, reached = [],{}
        for env in range(2):
            v, path = forward(a,n,trust,program,env)
            if v[env] != value[env]:
                raise ArithmeticError("tape")
            rows.append(v)
            reached.update(path)
        table.append(rows)
        if save:
            programs.append(reached)
    pair = [tuple((1-alpha)*r+alpha*v for r,v in zip(*seq)) for seq in zip(*table)]
    losses = [oracle[k]-pair[k][k] for k in range(2)]
    if not losses[0] == losses[1] == F(item["blind" if blind else "adaptive"]):
        raise ArithmeticError("risk")
    return pair,alpha,programs


def install(k,key,save=False):
    fee,copy,trust,e = map(int,k)
    m,n = map(int,key)
    a = e,m
    item = OLD[k]["records"][key].copy()
    if fee != 1 or F(item["blind"]) <= F(item["adaptive"]):
        raise ValueError("select a strict improvement")
    from .finance import scheduled, mix
    points = scheduled(a,(0,)*n,1,bool(copy),bool(trust))
    item["blind_q"] = mix(points, (points[0][0],points[-1][1]))[1]
    direct,t,programs = run(a,n,bool(copy),bool(trust),item,False,save)
    baseline,b,_ = run(a,n,bool(copy),bool(trust),item,True,False)
    x,y = direct
    q = F(item["prior"])
    d = x[0]+y[1]-x[1]-y[0]
    joint = (1-q)*x[0]+q*y[1]
    shuffled = joint-q*(1-q)*d
    frozen = max((1-q)*u+q*v for u,v in points)/(SCALE*ROUND**n)
    gain = F(item["blind"])-F(item["adaptive"])
    if d < 0 or shuffled > frozen or frozen > joint:
        raise ArithmeticError("independent test")
    return dict(loss=F(item["adaptive"]), prior=q, change=d, gain=gain, blind=baseline,
                table=direct, weights=(t,b), cut=1-4*gain/d if d else None,
                scores=(joint,shuffled,frozen), survival=[z[2]-s[2] for z,s in zip(direct,baseline)],
                birth=float(ADMIT**2*BENEFIT*gain), more=bool(x[6]+y[6]), programs=programs)
