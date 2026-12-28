"""Calibration and deployment share the producer. They share no absolute sign."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from .policy import Plan, TEST, REST, mix
from .forward import contacts, operate

B = F(7,8)
HALF = F(1,2)


@lru_cache(None)
def cut(h):
    trials = json.loads(Path(__file__).with_name("signmix.json").read_text())["results"]
    q = trials[f"j{h}"]["cut"]
    return F(q) if q else F(1)


def limit(k,mode):
    u = dict(full=1,hit=1,life=F(7,8),mute=0)[mode]
    return F((1+u)**k+(1-u)**k,2)


def claims(total,k,mode):
    odds = limit(k,mode)
    return odds/(1+odds)>cut(total-k)


@lru_cache(None)
def readings(mode,sense=0,preset=False):
    return contacts(TEST,sense,True,mode,preset)


def joint(mode,rules,preset=False):
    """Joint masses (fixed, reset) given both passive receiver survivals."""
    rows = {}
    for y,(a,b,c) in readings(mode,0,preset):
        for z,(u,v,r) in readings(mode,rules.get(y,0),preset):
            rows[y+z] = F(a*u+b*v,4*REST**2),F(c*r,2*REST**2)
    return rows


@lru_cache(None)
def deployment(h,p):
    if p<=cut(h):
        return (B**h,)*3
    plan = Plan()
    table = plan.compile(h,p)
    z = operate(table,True)
    if z["score"]!=plan.vector(h,p) or z!=operate(table,True,preset=True):
        raise ArithmeticError("physical delivery")
    return z["score"]


def strategy(h,mode,adaptive):
    letters = [y for y,_ in readings(mode)]
    codes = product((0,1),repeat=len(letters)) if adaptive else [(0,)*len(letters)]
    best = None
    acc_min,acc_max = F(1),F(0)
    for code in codes:
        rule = dict(zip(letters,code))
        table = joint(mode,rule)
        if table!=joint(mode,rule,True):
            raise ArithmeticError("tickets")
        success = replay = trigger = F(0)
        enabled,posterior = [],{}
        for key,(a,b) in table.items():
            p = a/(a+b)
            v = deployment(h,p)
            success += (a+b)*mix(v,p)
            replay += (a+b)*mix(v,HALF)
            posterior[key] = p
            if mix(v,p)>B**h:
                trigger += a+b
                enabled.append(key)
        accuracy = sum(max(z) for z in table.values())
        acc_min,acc_max = min(acc_min,accuracy),max(acc_max,accuracy)
        value = B**2*success
        if best is None or value>best["value"]:
            best = dict(value=value,rule=rule,enabled=enabled,trigger=trigger,
                        posterior=posterior,replay=B**2*replay,classification=accuracy)
    return dict(**best,range=[acc_min,acc_max])
