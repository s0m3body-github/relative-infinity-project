"""Pass through the same calibrated local pair of couplers twice."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..retention import loan
from ..retention.flight import terminal
from .world import age, local, transit


def delay(kind):
    if kind not in ("before","after","early","blind"):
        raise ValueError(kind)
    return int(kind!="early")


@lru_cache(None)
def emitted(route,v,kind,sign,b):
    # For completed paths. The challenge and reply are internal to the line.
    duration = route.t+route.distance+delay(kind)
    aged = age(b,duration,route.retention)
    packets = Counter()
    for r,f1,f2,drift,g,t in product(loan.BITS,repeat=6):
        w = aged[t]*(1+v*(1-2*drift))*(1+6*g)/128
        if not w:
            continue
        actuator = b^f1
        send = r^f1^sign
        inversion = f2^sign^drift
        if kind in ("before","blind"):
            actuator ^= f2
            send ^= inversion
        reply = g*(send^t)
        if kind in ("after","early"):
            reply ^= inversion
            actuator ^= f2
        packets[actuator,r,reply] += w
    return packets


def evidence(packets,blind=False):
    """Project to the posterior table. The first index is a scorer label only."""
    data = Counter()
    for (b,r,y),w in packets.items():
        data[b,r^y if blind else 2*r+y] += w
    return data


def alignment(route,v,kind):
    return v*route.retention**(route.t+route.distance+delay(kind))


def value(route,v,kind):
    x = abs(alignment(route,v,kind))
    if route.fee==2:
        return route.success/2
    gain = F(7,256)*(7*x-6) if kind=="before" else F(49,128)*x-F(3,8)
    return route.success*(F(7,8)+max(0,gain))


def programs(route,v,kind):
    # Resolve all local observations against all original terminal rules.
    table = evidence(emitted(route,v,kind,0,0),kind=="blind")
    actions = loan.totals(4-route.fee,5)
    if actions!=loan.totals(4-route.fee,6):
        raise ArithmeticError("maintenance changes the action set")
    winners = {}
    total = F(0)
    for j in range(2 if kind=="blind" else 4):
        x,y = table[0,j],table[1,j]
        w,neg = max((x*a+y*b,-i) for i,(a,b) in enumerate(actions))
        winners[j] = -neg
        total += w
    rules = tuple(winners[r^y if kind=="blind" else 2*r+y]
                  for r,y in product(loan.BITS,repeat=2))
    return route.success*total/loan.D,rules


def solve(z,route,v,kind):
    """The paid value factors out of the posterior on the original bodies."""
    if route.source!="visit" or route.write or route.window!=2*route.distance:
        raise ValueError("use a complete scheduled visit")
    chance,rules = programs(route,v,kind)
    n,d = chance.numerator, chance.denominator
    rows = loan.incoming(z)
    total = sum(sum(w[:2]) for w in rows.values())

    def gate(bank):
        pool = {}
        for match in loan.PAIRS:
            for i,j in match:
                if (i,j) in pool:
                    continue
                w = tuple(map(sum,zip(bank[i],bank[j])))
                goal,_,index = loan.action(4,w)
                buy = sum(w[2:])*n*loan.D
                pool[i,j] = max((goal*d,0,(index,)),(buy,-sum(w[:2]),rules))
        def grade(match):
            return tuple(map(sum,zip(*(pool[e][:2] for e in match))))
        match = max(loan.PAIRS,key=grade)
        return grade(match),match,[pool[e][2] for e in match]

    best = None
    for code in loan.ENCODERS:
        sectors = [gate(loan.cells(rows,a,code,route.p)) for a in loan.BITS]
        rank = tuple(map(sum,zip(*(s[0] for s in sectors))))
        if best is None or rank>best[0]:
            best = rank,code,sectors
    (goal,cost),code,sectors = best
    scale = total*route.p.denominator
    return dict(code=code,maps=[s[1] for s in sectors],rules=[s[2] for s in sectors],
                paid=F(-cost,scale),score=F(goal,16*loan.D*scale*d),trip=chance)


def replay(policy,z,route,v,kind,sign,m):
    device,event,groups,paid,export = local(route,policy,z)
    trip = transit(route)
    final = Counter()
    for (k,b,a,c),mass in groups.items():
        if (a,c) not in device.after:
            final[k,b,a,4,device.dispatch(c,a,4)] += mass
            continue
        for (new,r,y),u in emitted(route,v,kind,sign,b).items():
            cell = device.recheck(c,a,r,y)
            rule = device.paid_index[a][cell]
            final[k,new,a,4-route.fee,rule] += mass*u*trip["returned"]
    lost = paid*(1-trip["returned"])
    if sum(final.values())+lost!=1:
        raise ArithmeticError("lost population")
    score = live = bill = F(0)
    for (k,b,a,e,rule),mass in final.items():
        survivors,charge = terminal(rule,b,e,m)
        score += mass*survivors*(15 if k==a else 1)/(16*loan.D)
        live += mass*survivors/loan.D
        bill += mass*charge/loan.D
    uses = paid*(2 if kind in ("before","blind") else 1+trip["returned"])
    return dict(score=score,paid=paid,alive=live,births=event*score,lost=lost,
                contacts=paid*trip["reached"],uses=uses,export=export,
                fuel_per_birth=route.distance*F(137,128)+event*paid*trip["work"],
                body_per_birth=4+event*(paid*route.fee+bill))
