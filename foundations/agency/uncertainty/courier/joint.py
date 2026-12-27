"""Simultaneous local observers interacting via the moving spin register."""
from functools import lru_cache
from itertools import product
from math import prod
from . import access as a


@lru_cache(None)
def paths(i,axis,deadline):
    target = a.AXES.index(axis)
    out = []
    letters = tuple((0,*(a.initial(i,t,b) for b in "XYZ")) for t in range(1,deadline+1))
    for steps in product(range(4),repeat=deadline):
        key = 0
        for seq,r in zip(letters,steps):
            key ^= seq[r]
        if key==target:
            out.append(tuple((k+1,a.AXES[r]) for k,r in enumerate(steps) if r))
    return sorted(out,key=lambda item:(len(item),item))


def edge(i,first,j,second):
    return sum(a.anti(a.initial(i,t,x),a.initial(j,u,y))
               for t,x in first for u,y in second if t<u)%2


def graph(team):
    sites = sorted(team)
    rows = []
    for k,i in enumerate(sites):
        rows.append(sum(edge(i,team[i],j,team[j])<<l for l,j in enumerate(sites) if k!=l))
    if any((row>>j&1)!=(rows[j]>>i&1) for i,row in enumerate(rows) for j in range(len(rows))):
        raise ArithmeticError("different logical targets")
    return rows


def probabilities(rows,sign):
    size = 1<<len(rows)
    def crossings(x):
        return sum((x&row&((1<<i)-1)).bit_count() for i,row in enumerate(rows) if x>>i&1)
    amplitudes = [(-1)**(crossings(x)+sign*x.bit_count()) for x in range(size)]
    return [(sum(amp*(-1)**((k&x).bit_count()) for x,amp in enumerate(amplitudes))/size)**2
            for k in range(size)]


def choose(sites,axis):
    """Stop only at a compatible deadline. Prune subtrees by contact cost."""
    log = []
    for t in range(1,11):
        options = {i:paths(i,axis,t) for i in sites}
        total = prod(len(v) for v in options.values())
        if not total:
            log.append(0)
            continue
        log.append(total)
        order = sorted(sites,key=lambda i:len(options[i]))
        best,price = None,1+t*len(sites)
        def search(partial,remaining,spent):
            nonlocal best,price
            if not remaining:
                best,price = dict(partial),spent
                return
            i = remaining[0]
            least = sum(len(options[j][0]) for j in remaining[1:])
            for path in options[i]:
                if spent+len(path)+least>=price:
                    break
                if all(not edge(i,path,j,q) for j,q in partial.items()):
                    partial[i] = path
                    search(partial,remaining[1:],spent+len(path))
                    del partial[i]
        search({},order,0)
        if best is not None:
            return dict(deadline=t,team=best,cost=price,products=log)
    return dict(deadline=None,products=log)
