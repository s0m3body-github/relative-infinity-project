"""Three executions of the four-station law. All arithmetic in Q(sqrt(2))."""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from .cluster import SETTINGS, ORDERS, INPUTS, SEEDS, law, quiet, handed, record, weights


@dataclass(frozen=True)
class Number:
    a: F = F(0)
    b: F = F(0)

    def __add__(self,x):
        if not isinstance(x,Number):
            return Number(self.a+x,self.b)
        return Number(self.a+x.a,self.b+x.b)

    __radd__ = __add__

    def __neg__(self):
        return Number(-self.a,-self.b)

    def __sub__(self,x):
        return self + (-x)

    def __rsub__(self,x):
        return -self + x

    def __mul__(self,x):
        if not isinstance(x,Number):
            return Number(self.a*x,self.b*x)
        return Number(self.a*x.a+2*self.b*x.b,self.a*x.b+self.b*x.a)

    __rmul__ = __mul__

    def __truediv__(self,x):
        other = x if isinstance(x,Number) else Number(x)
        norm = other.a**2 - 2*other.b**2
        return self * Number(other.a,-other.b) * (F(1)/norm)

    def positive(self):
        if self.a*self.b >= 0:
            return self.a+self.b>0
        return (self.a>0)==(self.a**2 > 2*self.b**2)

    def __gt__(self,x):
        return (self-x).positive()

    def __le__(self,x):
        return not (self-x).positive()

    def __ge__(self,x):
        return not (x-self).positive()

    def parts(self):
        return [str(self.a),str(self.b)]


@lru_cache(None)
def law_row(setting,v):
    # Joint event. There is no scheduling variable in this expression.
    return {out:law(setting,out,Number(0,v/2),v) for out in SETTINGS}


@lru_cache(None)
def partial(available,v):
    # Complete absent settings in one fixed way. No later input is used.
    known = dict(available)
    full = tuple(known.get(i,0) for i in range(4))
    weights = defaultdict(Number)
    for word,mass in law_row(full,v).items():
        weights[tuple(word[i] for i,_ in available)] += mass
    return weights


def fresh(setting,order,v):
    """Produce irrevocable answers one at a time along every supported path."""
    prefix = ()
    reach = {():Number(1)}
    linear = square = Number()
    for i in order:
        prefix += ((i,setting[i]),)
        marginal = partial(prefix,v)
        next_reach = {}
        for history,weight in reach.items():
            left,right = [marginal[history+(x,)] for x in range(2)]
            if left+right!=weight or (-left).positive() or (-right).positive():
                raise ArithmeticError("later settings changed the past")
            if weight.positive():
                p = right/weight
                u = 4*p*(1-p)
                linear += weight*u
                square += weight*weight*u
                next_reach[history+(0,)] = weight*(1-p)
                next_reach[history+(1,)] = weight*p
            else:
                for x in (0,1):
                    next_reach[history+(x,)] = Number()
        reach = next_reach
    return {tuple(out[order.index(i)] for i in range(4)):w for out,w in reach.items()},linear,square


@lru_cache(None)
def programs(v):
    # Preparation independent of settings, order and latch.
    inverse, aligned, local, repair = weights(Number(0,v/2),v)
    repair = Number() + repair
    result = []
    for seed in product(range(2),repeat=5):
        result.append((quiet(seed,1),False,Number(inverse/32)))
        result.append((quiet(seed,0),False,aligned/32))
    for f,seed in product(INPUTS,SEEDS):
        base = handed(f,seed)
        result.extend(((base,False,local/32),(base,True,repair/32)))
    if any((-w).positive() for _,_,w in result) or sum(w for _,_,w in result)!=Number(1):
        raise ArithmeticError("invalid preparation")
    return result


def stored(setting,order,v):
    weights = dict.fromkeys(SETTINGS,Number())
    for base,repair,w in programs(v):
        word = record(base,setting,order,repair)
        weights[word] += w
    return weights


FIRST = (1,0,2,3)
SWITCH = (0,2,3,1)


def access(setting,v):
    """Alternative second preparation and a physical copy of B's first table."""
    donor = defaultdict(Number)
    opposite = dict.fromkeys(SETTINGS,Number())
    changed = tapped = independent = Number()
    for base,_,w in programs(v):
        donor[base[1]] += w
    for base,repair,w in programs(v):
        # Flip both A and B responses and the second D response. This is
        # an involution on programs that uses no future inputs.
        a,b,c,d = base
        other = ((1-a[0],1-a[1]),(1-b[0],1-b[1]),c,(d[0],1-d[1]))
        x = record(base,setting,FIRST,repair)
        y = record(other,setting,FIRST,repair)
        opposite[y] += w
        changed += w*int(x!=y)
        tapped += w*int(b[setting[1]]==x[1])
        for copy,mass in donor.items():
            independent += w*mass*int(copy[setting[1]]==x[1])
    if opposite!=law_row(setting,v):
        raise ArithmeticError("second marginal")
    return changed,tapped,independent


@lru_cache(None)
def retained_pair(setting,order,v):
    weights = defaultdict(Number)
    for base,repair,w in programs(v):
        old = record(base,setting,FIRST,repair)
        new = record(base,setting,order,repair)
        weights[old,new] += w
    return weights


def retention(setting,v,h):
    """Latch uses the same program in both trials with probability h."""
    p = law_row(setting,v)
    results = []
    for order in (FIRST,SWITCH):
        kept = retained_pair(setting,order,v)
        changed = Number()
        for x,y in product(SETTINGS,repeat=2):
            # Stored at preparation, then conditionally renewed.
            w = h*kept[x,y] + (1-h)*p[x]*p[y]
            # Fresh first program, retained for possible use during the second.
            if p[x].positive():
                second = h*(kept[x,y]/p[x]) + (1-h)*p[y]
                if w!=p[x]*second:
                    raise ArithmeticError("different joint history")
            elif w!=Number():
                raise ArithmeticError("impossible first outcome")
            if x!=y:
                changed += w
        results.append(changed)
    return tuple(results)


def compare(setting,v):
    target = law_row(setting,v)
    collision = 2*(1-sum(w*w for w in target.values()))
    scores = set()
    for order in ORDERS:
        distribution,linear,square = fresh(setting,order,v)
        if distribution!=target or stored(setting,order,v)!=target or square!=collision:
            raise ArithmeticError("order changed a record or joint score")
        scores.add(linear)
    latch = {}
    repair = Number() + weights(Number(0,v/2),v)[-1]
    for h in (F(0),F(1,2),F(1)):
        a,b = retention(setting,v,h)
        if a!=(1-h)*collision/2 or b-a!=h*repair/4:
            raise ArithmeticError("wrong latch excess")
        latch[str(h)] = [a.parts(),b.parts()]
    controls = access(setting,v)
    if controls!=(Number(1),Number(1),Number(F(1,2))):
        raise ArithmeticError("alternate coupling or tap")
    return dict(flags=[], joint=collision.parts(), orders=len(ORDERS),
                access=[c.parts() for c in controls],
                linear=sorted(x.parts() for x in scores), latch=latch)
