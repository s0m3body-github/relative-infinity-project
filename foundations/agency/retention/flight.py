"""Forward execution using wired local transitions. Truth enters the world and scoring only."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..lifetime.forward import visible
from .loan import D, RULES, BITS, permutation


class Receiver:
    """Compile the two contact stages. The paid probe replaces the old memory cell."""
    def __init__(self, policy):
        self.write = policy["code"]
        self.arrival = permutation(policy)
        self.rules = policy["rules"]
        self.paid_index = []
        self.after = {}
        for a in BITS:
            ids = sorted({j for options in self.rules[a] if len(options)==4 for j in options})
            if len(ids)>3:
                raise ValueError("the restored register overflows")
            self.paid_index.append(ids)
            for cell,options in enumerate(self.rules[a]):
                if len(options)==4:
                    self.after[a,cell] = tuple(ids.index(j) for j in options)

    def receive(self, state, message):
        out = self.arrival[2*state+message]
        return out//4, (out//2)%2, out%2

    def recheck(self, cell, a, r, l):
        return self.after[a,cell][2*r+l]

    def dispatch(self, cell, a, energy):
        return self.paid_index[a][cell] if energy==3 else self.rules[a][cell][0]


@lru_cache(None)
def population(z):
    # A matched energy return at four requires switch=polarity and drain=2 on
    # each side. Their joint factor is (1/2 * 1/4)^2 under either wiring.
    atoms = Counter()
    for k,b,a,r,u,v in product(BITS,repeat=6):
        if u*(a^k):
            continue
        mass = (z.numerator if k!=b else z.denominator-z.numerator)*(1+6*u)*(1+6*v)
        if mass:
            atoms[k,b,a,r,v*(r^b)] += mass
    return atoms, 2*z.denominator*64*4*64


@lru_cache(None)
def terminal(rule,b,e,m):
    live = charge = 0
    for op in RULES[rule]:
        r,f,l,c = op
        live += sum(visible(6,e,m,b,14,op).values())
        if r<0:
            charge += D*(c>=0)
        else:
            # Explicit frequencies pay for unsuccessful paths as well.
            for switch,g in product(BITS,repeat=2):
                if l==g*(r^(f*switch)):
                    charge += (D//32)*(1+6*g)*(1+(c>=0))
    return live,charge


def execute(policy,z,p,h,m=5):
    device = Receiver(policy)
    births,den = population(z)
    total = sum(births.values())
    paid = out = live = bill = goal = 0
    sub = Counter()
    probe_scale = 32*h.denominator
    for (k,b,a,r,l),n in births.items():
        state = device.write[2*r+l]
        for flip,count in enumerate((p.denominator-p.numerator,p.numerator)):
            cell,answer,g = device.receive(state^flip,a)
            if answer!=a:
                raise ValueError("receipt changed the protected answer")
            w = n*count
            out += w*g
            if (answer,cell) not in device.after:
                sub[k,b,answer,4,device.dispatch(cell,answer,4)] += w*probe_scale
                continue
            paid += w
            # The old switch persists or is replaced before the recheck.
            for t,report,gate in product(BITS,repeat=3):
                weight = h.denominator+(h.numerator if t==b else -h.numerator)
                mark = device.recheck(cell,answer,report,gate*(report^t))
                sub[k,b,answer,3,device.dispatch(mark,answer,3)] += w*weight*(1+6*gate)
    scale = total*p.denominator
    if sum(sub.values())!=scale*probe_scale:
        raise ArithmeticError("lost histories")
    for (k,b,answer,e,rule),w in sub.items():
        survivors,charge = terminal(rule,b,e,m)
        live += w*survivors
        bill += w*charge
        goal += w*survivors*(15 if k==answer else 1)
    amount = F(paid,scale)
    event = F(total,den)
    score = F(goal,16*scale*probe_scale*D)
    return dict(score=score,alive=F(live,scale*probe_scale*D),event=event,
                paid=amount,export=F(out,scale),births=event*score,
                charges=amount+F(bill,scale*probe_scale*D))


def replay_check(policy,z,p,h):
    flags = []
    for m in (5,6):
        record = execute(policy,z,p,h,m)
        for key in ("score","event","births","alive","export","paid"):
            if policy[key]!=record[key]:
                flags.append([m,key])
    return flags
