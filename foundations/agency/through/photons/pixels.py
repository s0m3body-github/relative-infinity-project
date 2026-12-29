"""Exhaustive four-pixel circuits with a fresh and a fixed input per pixel."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import log2, prod

MASKS = range(16)
SIZE = tuple(x.bit_count() for x in MASKS)
LAYERS = tuple(tuple(x for x in MASKS if SIZE[x]==n) for n in range(5))


def response(initial, outgoing, cut=None):
    """Two one-tick links. The return controls the order of two local toggles."""
    received = outgoing
    returned = received if cut is None else cut
    cells = [initial,initial]
    cells[returned] ^= 1
    visited = tuple(cells)
    cells[1-returned] ^= 1
    return returned,visited,cells[0] & cells[1]


def history(gate, stored, fresh, sealed=None):
    fired = stored | (fresh if sealed is None else sealed)
    return response(0,int(fired in gate))


def counts(gate):
    # For fired set x containing s there are 2^|s| fresh inputs with s OR f == x.
    return tuple((1<<SIZE[s])*sum(x&s==s for x in gate) for s in MASKS)


def entropy_key(c):
    # U = 4 - log2(key)/256. Integer comparison has no log rounding.
    return prod(n**n*(16-n)**(16-n) for n in c)


def measures(c):
    return 4-log2(entropy_key(c))/256, sum(n*(16-n) for n in c)/2048


def keys(gate):
    by_weight = tuple(tuple(x for x in gate if SIZE[x]==n) for n in range(5))
    layers = tuple(map(len,by_weight))
    singles = layers,tuple(sum(bool(x&bit) for x in group)
                           for group in by_weight for bit in LAYERS[1])
    joint = Counter((SIZE[x],SIZE[y],SIZE[x&y]) for x in gate for y in gate)
    paired = singles,tuple(sorted(joint.items()))
    # With one-pixel profiles known, only weight 2 remains undetermined.
    return layers,singles,paired,(paired,tuple(sorted(by_weight[2])))


def gates(n1,n2):
    for shape in product((0,1),(n1,),(n2,),range(5),(0,1)):
        for group in product(*(combinations(layer,k) for k,layer in zip(shape,LAYERS))):
            yield tuple(sorted(x for part in group for x in part))


def witness(results,which):
    k = (lambda r:-r[1]) if which==0 else (lambda r:r[2])
    lo = min(results,key=k)
    hi = max(results,key=k)
    def example(record):
        gate,_,_,c = record
        u,d = measures(c)
        return dict(masks=gate,histogram=sorted(Counter(c).items()),bits=u,change=d)
    a,b = example(lo),example(hi)
    quantity = "bits" if which==0 else "change"
    return dict(gap=b[quantity]-a[quantity],low=a,high=b)


def analyze(groups):
    unresolved = [0]*17
    changes = 0
    best = [{},{}]
    strongest = {}
    for family in groups.values():
        changes += len({r[2] for r in family})>1
        for w in (0,1):
            if len({r[1+w] for r in family})>1:
                proposal = witness(family,w)
                if proposal["gap"]>best[w].get("gap",-1):
                    best[w] = proposal
        # Number of original classes still admitting two different U's with
        # the same first j moments, using exact integer powers.
        active = [family] if len({r[1] for r in family})>1 else []
        j = 0
        while active:
            unresolved[j] += 1
            if j==2:
                for rows in active:
                    same = witness(rows,0)
                    if same["gap"]>strongest.get("gap",-1):
                        strongest = same
            j += 1
            parts = []
            for rows in active:
                bins = defaultdict(list)
                for r in rows:
                    bins[sum(n**j for n in r[3])].append(r)
                parts.extend(rows for rows in bins.values() if len({r[1] for r in rows})>1)
            active = parts
    return dict(classes=len(groups),uncertain=unresolved,change=changes,
                entropy_gap=best[0],change_gap=best[1],same_change=strongest)


def compare(n1,n2):
    groups = [defaultdict(list) for _ in range(4)]
    total = 0
    for gate in gates(n1,n2):
        c = counts(gate)
        record = gate,entropy_key(c),sum(n*(16-n) for n in c),c
        for key,bins in zip(keys(gate),groups,strict=True):
            bins[key].append(record)
        total += 1
    return dict(flags=[],gates=total,levels=list(map(analyze,groups)))
