"""First-return transducer, exact joint payoffs and a separate two-body execution."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..lifetime.cell import D, WAIT
from ..lifetime.forward import visible
from ..lifetime.mark import RULES
from ..surprise.carry import deliveries
from ..surprise.demand import envelope, value

BITS = (0,1)
TIMES = ("free", "early", "before_cap", "after_cap", "locked")


@lru_cache(None)
def records(e, m, op, fee, sensor, error):
    """Integer tickets by accessible record. Hidden inputs are summed before optimization."""
    r, flip, movement, command = op
    paid = r>=0
    direct = command!=WAIT
    balance = e-(fee=="early")-paid-direct
    if balance<=0 or (fee=="before_cap" and balance==1):
        return ()
    out = Counter()
    for switch, gate, coin, k in product(BITS,repeat=4):
        if paid and gate*(r^(flip*switch))!=movement:
            continue
        tickets = (14 if gate else 2)*(1 if paid else 2)
        route = command^switch^k if direct else coin
        energy = min(8,balance+6*(1-route)-(fee=="before_cap"))-(fee=="after_cap")
        memory = min(8,m+6*route)
        for drain,age in product(BITS,repeat=2):
            x,y = energy-2-2*drain, memory-2-age
            # At the locked fee an insolvent sender scores zero. No new reading.
            if x<=int(fee=="locked") or y<=0:
                continue
            weight = tickets*(3-2*drain)*(1+2*age)
            tag = {"none":None, "pulse":route, "drain":drain if x==4 else None}[sensor]
            if tag is None:
                out[x,y,-1,k] += weight*error.denominator
            else:
                out[x,y,tag,k] += weight*(error.denominator-error.numerator)
                out[x,y,tag^1,k] += weight*error.numerator
    return tuple((x,y,out[x,y,z,0],out[x,y,z,1])
                 for x,y,z in sorted({p[:3] for p in out if out[p]}))


@lru_cache(None)
def return_values(x,y,i,j,r):
    wait, options = deliveries(x,y)
    def score(p):
        a,b = i*p[0],j*p[1]
        return a+b,16*(a+b)+r*abs(a-b)
    cloud = [score(p) for p in options]
    live, best_tie = max(cloud)
    return live, best_tie, max(v for _,v in cloud), score(wait)[1]


@lru_cache(None)
def scan(e, m, r=14, *, fee="free", sensor="none", error=F(0)):
    """r in sixteenths. Link fees apply to transfer only. Each record admits its own plan."""
    if fee not in TIMES or not 0<=error<=1:
        raise ValueError("unrecognized transfer setting")

    @lru_cache(None)
    def action(op):
        row = [0]*6
        for x,y,i,j in records(e,m,op,fee,sensor,error):
            row[0] += 16*(i+j)
            row[1] += r*abs(i-j)
            if fee=="free":
                for n,v in enumerate(return_values(x,y,i,j,r),2):
                    row[n] += v
        return row

    programs = [tuple(map(sum,zip(*map(action,rule)))) for rule in RULES]
    scale = D*error.denominator*2
    front = envelope({p[:2] for p in programs})
    result = dict(send=tuple((F(a,32*scale),F(b,32*scale)) for a,b in front))
    if fee=="free":
        live,tie = max(p[2:4] for p in programs)
        result.update(life=F(live,D*scale), life_score=F(tie,32*D*scale),
                      own=F(max(p[4] for p in programs),32*D*scale),
                      wait=F(max(p[5] for p in programs),32*D*scale))
    return result


def allocate(total, fixed=None):
    """Every positive ordered split at fixed total. Choose route before evidence."""
    splits = {}
    for a in range(max(1,total-8),min(8,total-1)+1):
        if fixed is not None and fixed!=a:
            continue
        origin,receiver = scan(a,8),scan(total-a,8)
        s = receiver["life"]
        splits[a] = origin["own"], tuple((s*x,s*y) for x,y in origin["send"])
    own = max(x for x,_ in splits.values())
    lines = [p for _,seq in splits.values() for p in seq]
    perfect = value(lines,1)
    if value(lines,0)>=own:
        raise ArithmeticError("check the zero-copy endpoint")
    cut = min(((own-x)/y for x,y in lines if y), default=F(2))
    return dict(own=own, send0=value(lines,0), send1=perfect,
                tie=cut if cut<=1 else None,
                personal=[a for a,(x,_) in splits.items() if x==own],
                perfect=[a for a,(_,seq) in splits.items() if value(seq,1)==perfect],
                splits=splits)


@lru_cache(None)
def receiver(k):
    """At (8,8), wait twice. The received bit is protected and cannot steer the pulses."""
    wait = RULES[0][0]
    return F(sum(n*sum(visible(6,x,y,k,14,wait).values())
                 for (x,y),n in visible(6,8,8,k,14,wait).items()),D*D)


def pair(fee,k,b):
    """Direct balanced sender at (8,8). Score both new wirings, link branches and target."""
    rows = Counter()
    for t,r,g,x,y in product(BITS,repeat=5):
        prob = F((1+6*g)*(3-2*x)*(1+2*y),512)
        l = g*(r^t)
        energy = 8-int(fee=="early")-2
        route = t^k  # fixed command zero
        energy += 6*(1-route)
        memory = 8+6*route
        if fee=="before_cap":
            energy -= 1
        spill = max(energy-8,0)+max(memory-8,0)
        energy = min(8,energy)-int(fee=="after_cap")-2-2*x
        memory = min(8,memory)-2-y
        infer = int(energy<=(4 if fee in ("locked","free") else 3))
        latch = r^l^infer
        energy -= int(fee=="locked")
        if min(energy,memory)<=0:
            raise ArithmeticError("fee killed a sender")
        if energy+memory+spill+2+4+2*x+y+int(fee!="free")!=22:
            raise ArithmeticError("unbalanced external pulse")
        rows[latch] += prob
        rows["overflow"] += spill*prob
        rows["energy"] += energy*prob
        rows["maintenance"] += memory*prob
    if rows[0]+rows[1]!=1:
        raise ArithmeticError("missing first transfers")
    score = F(0)
    for k2,answer,copy,coin,target in product(BITS,repeat=5):
        payload = answer if copy else coin
        task = F(15 if target==k else 1,16)
        score += (rows[answer]*receiver(k2)*(b if copy else 1-b)
                  * task*(payload==target)/4)
    return dict(score=score, correct=rows[k], overflow=rows["overflow"],
                energy=rows["energy"], maintenance=rows["maintenance"])
