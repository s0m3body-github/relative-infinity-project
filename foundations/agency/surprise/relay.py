"""Coin-level histories and a receiver restricted to its own payload."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

HALF = F(1,2)
Q = F(7,8)
ROUTES = {"own":(0,0), "send":(1,1), "by_hit":(1,0), "by_miss":(0,1)}


def weights(p):
    return p.denominator-p.numerator,p.numerator


def history(write, noise=F(0), *, seed=HALF, reveal=False, q=Q):
    # Frozen flip, fixed first command cost, same random tickets for the sham.
    counts = Counter()
    for k,t,r,b,g,mask,drain,age in product(range(2),repeat=8):
        n = (weights(q)[g]*weights(seed)[b]*weights(noise)[mask]*
             (3,1)[drain]*(1,3)[age])
        if n==0:
            continue
        movement = g*(r ^ t)
        command = r ^ b if write else r ^ b ^ movement
        pulse = command ^ t ^ k
        # The command and pulse are fixed before the write copy is disturbed.
        z = b ^ movement ^ mask if write else b
        e = min(8,1+6*(1-pulse))-2-2*drain
        m = 8-2-age
        key = (k,t,r,g,movement,command,z,e,m,e>0)
        counts[key+(b,)*reveal] += n
    total = sum(counts.values())
    return Counter({state:F(count,total) for state,count in counts.items()})


def distance(a,b):
    return sum(abs(a[k]-b[k]) for k in a.keys()|b.keys())/2


def retained(law):
    out = Counter()
    for (k,_,_,_,hit,_,z,_,_,alive),mass in law.items():
        if alive:
            out[k,hit,z] += mass
    return out


def accuracy(law):
    live = retained(law)
    return sum(p for (k,_,z),p in live.items() if z==k)/sum(live.values())


def route_accuracy(law, index):
    # External diagnostic. The route alone can carry information if it depends on Z.
    groups = Counter()
    for row,p in retained(law).items():
        groups[row[index],row[0]] += p
    return sum(max(groups[l,0],groups[l,1]) for l in (0,1))/sum(groups.values())


def deliver(law,b,*,s=F(3,4),r=Q,rekey=False,invert=False):
    """Choose one of four fixed routes using at most the hit flag."""
    values = Counter({k:F(0) for k in ROUTES})
    for (k,hit,z),p in retained(law).items():
        for name,rule in ROUTES.items():
            relay = rule[hit]
            # Terminate original on transfer. No evidence survives except payload.
            for new,copy,spare,relevant,coin in product((0,1),repeat=5):
                mass = p*(1 if relay else s)/8
                chance = b if relay else F(1)
                mass *= (chance if copy else 1-chance)*(r if relevant else 1-r)
                target = (new if relay and rekey else k) if relevant else coin
                payload = z if copy else spare
                if (payload ^ int(invert)) == target:
                    values[name] += mass
    return values
