"""Forward population on a clocked path. Inspectors can see more than receivers."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..retention.flight import Receiver, population, terminal
from ..retention.loan import BITS, D


@lru_cache(None)
def transit(path):
    """Report the active mass and attempted edges through the deadline."""
    live,work = F(1),F(0)
    location = path.distance
    site = path.distance if path.source=="copy" else 0
    reached = live if location==site else F(0)
    steps = []
    for slot in range(1,path.window+1):
        if reached and location==path.distance:
            break
        if not live:
            break
        work += live
        location += 1 if reached else -1
        live *= path.s
        if location==site:
            reached = live
        steps.append((path.t+slot,location,live))
    returned = live if location==path.distance and reached else F(0)
    return dict(reached=reached,returned=returned,work=work,steps=steps)


def age(bit,dt,rate):
    mass = [F(bit==u) for u in BITS]
    for _ in range(dt):
        mass = [rate*v+(1-rate)/2 for v in mass]
    return mass


@lru_cache(None)
def departures(path,b):
    """Conditional on a completed trip. Apply a local flip, gate and swap."""
    site = b if path.source!="replay" else None
    dt = path.t+(0 if path.source=="copy" else path.distance)
    dist = age(site,dt,path.retention) if site is not None else (F(1,2),F(1,2))
    changes = [(0,0,F(1))] if path.turn is None else [
        (f,f^u,(1+path.turn*(1-2*u))/4) for f,u in product(BITS,repeat=2)]
    out = Counter()
    for f,reverse,weight in changes:
        for x,r,g,fresh in product(BITS,repeat=4):
            w = weight*dist[x]*(1+6*g)/32
            if w:
                challenge = r^reverse
                reply = g*(challenge^x)
                left = fresh if path.destructive else x
                out[b^f,r,reply,x,left] += w
    return out


@lru_cache(None)
def messages(path,b):
    report = Counter()
    for (new,r,y,_,_),mass in departures(path,b).items():
        report[new,r,y] += mass
    return report


def local(route,policy,z):
    # The donor has 9/128 transmission probability. The focus includes the
    # receiver's local energy test. The paid choice uses only (answer,cell).
    device = Receiver(policy)
    births,den = population(z)
    total = sum(births.values())
    flips = age(0,route.t,F(7,8))
    groups = Counter()
    export = paid = F(0)
    for (k,b,a,r,l),n in births.items():
        w = device.write[2*r+l]
        for flip in BITS:
            cell,answer,g = device.receive(w^flip,a)
            if answer!=a:
                raise ArithmeticError("changed answer")
            part = F(n,total)*flips[flip]
            export += g*part
            groups[k,b,a,cell] += part
            if (a,cell) in device.after:
                paid += part
    return device,F(total,den),groups,paid,export


def execute(policy,z,route,m=5):
    device,event,groups,paid,export = local(route,policy,z)
    trip = transit(route)
    final = Counter()
    energy = 4-route.write
    for (k,b,a,c),mass in groups.items():
        if (a,c) not in device.after:
            final[k,b,a,energy,device.rules[a][c][0]] += mass
            continue
        if not trip["returned"]:
            continue
        for (new,r,y),q in messages(route,b).items():
            mark = device.recheck(c,a,r,y)
            rule = device.paid_index[a][mark]
            final[k,new,a,energy-route.fee,rule] += mass*q*trip["returned"]
    lost = paid*(1-trip["returned"])
    if sum(final.values())+lost!=1:
        raise ArithmeticError("missing births")
    goal = alive = bill = F(0)
    for (k,b,a,e,rule),mass in final.items():
        survivors,charge = terminal(rule,b,e,m)
        alive += mass*survivors/D
        goal += mass*survivors*(15 if k==a else 1)/(16*D)
        bill += mass*charge/D
    touches = paid*trip["reached"]
    body = 4+route.write+event*(paid*route.fee+bill)
    fuel = (1+F(9,128))*route.distance+event*paid*trip["work"]
    return dict(score=goal,alive=alive,event=event,births=event*goal,paid=paid,
                export=export,lost=lost,contacts=touches,returns=paid-lost,
                swaps=touches*route.destructive,body_per_birth=body,fuel_per_birth=fuel)


def check(policy,z,route):
    one,two = [execute(policy,z,route,m) for m in (5,6)]
    flags = [key for key in ("score","event","births","paid","export","alive")
             if policy[key]!=one[key]]
    if one!=two:
        flags.append("maintenance")
    if route.success!=transit(route)["returned"]:
        flags.append("journey")
    return flags
