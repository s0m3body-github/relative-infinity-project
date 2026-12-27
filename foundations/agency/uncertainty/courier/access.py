"""Accessible sign products at a sequence of visits, modulo scalar phase."""
from functools import lru_cache
from itertools import product
from quantum.energy_exchange.assembly.memory.transfer import handoff, passage

AXES = "IXYZ"
EDGES = handoff.route()[0]


def number(word):
    return sum(AXES.index(x)<<(2*i) for i,x in enumerate(word))


def letters(index):
    return "".join(AXES[(index>>(2*i))&3] for i in range(4))


@lru_cache(None)
def anti(a,b):
    # The low two bits index the four Pauli letters on path zero.
    return sum(x!=y and x!="I" and y!="I" for x,y in zip(letters(a),letters(b)))%2


@lru_cache(None)
def inverse():
    lookup = {}
    for entry in product(AXES,repeat=4):
        word = "".join(entry)
        _,image = passage.push(word,EDGES)
        lookup[number(image)] = number(word)
    if len(lookup)!=256:
        raise ArithmeticError("noninvertible propagation")
    return lookup


@lru_cache(None)
def initial(body,lap,axis):
    key = AXES.index(axis)<<(2*body)
    for _ in range(lap):
        key = inverse()[key]
    return key


def products(body,visits,plain=False):
    """Minimum support for each product. Plain allows only signed readings."""
    best = {0:()}
    for t in reversed(visits):
        more = best.copy()
        for axis in "XYZ":
            p = initial(body,t,axis)
            for q,seq in best.items():
                if plain and anti(p,q):
                    continue
                new = p^q
                old = more.get(new)
                candidate = ((t,axis),)+seq
                if old is None or (len(candidate),candidate)<(len(old),old):
                    more[new] = candidate
        best = more
    return best


def solve(body,visits,axis,plain=False):
    return products(body,visits,plain).get(AXES.index(axis))


def operations(body,sequence):
    """A signed read on commuting steps and a quarter turn on the others."""
    q = 0
    out = []
    for t,axis in reversed(sequence):
        p = initial(body,t,axis)
        out.append((t,axis,"turn" if anti(p,q) else "read"))
        q ^= p
    return tuple(reversed(out))


def hidden_alternative(body,visits,axis):
    """A conserved indistinguishability witness, searched independently."""
    target = AXES.index(axis)
    for entry in product(AXES,repeat=4):
        word = "".join(entry)
        if not anti(number(word),target):
            continue
        moved = word
        for lap in range(1,max(visits,default=0)+1):
            _,moved = passage.push(moved,EDGES)
            if lap in visits and moved[body]!="I":
                break
        else:
            return word
    return None
