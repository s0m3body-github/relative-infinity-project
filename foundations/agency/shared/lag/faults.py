"""One-step delay. A bad output bit and a bad frame have different costs."""
from functools import lru_cache
from .delay import fixed,codes,run,read
from .ports import aligned


def plan(e):
    if not e:
        return fixed(1)
    return (0,1,1,2,2,0,2,1,0) + (2,2,1,1,0)*(e-1)


@lru_cache(None)
def distance(diff):
    # Cover the first remaining edge with its right endpoint, then skip
    # the next edge as well. This also constructs a maximum matching.
    size = 0
    while diff:
        if diff & 1:
            size += 1
            diff >>= 2
        else:
            diff >>= 1
    return size


def lengths(word):
    # XOR of two aligned laws may be arbitrary at 01 and 10, zero elsewhere.
    # Take the differences from the law with both mixed rows zero.
    basis = [0]*4
    for t,(x,y) in enumerate(zip(word,word[1:])):
        if x:
            basis[x-1] |= 1<<t
        if y:
            basis[y+1] |= 1<<t
    if 0 in basis:
        return 0,0
    cuts = [0]
    for v in basis:
        cuts += [k^v for k in cuts]
    return min(k.bit_count() for k in cuts[1:]), min(distance(k) for k in cuts[1:])


def damage(n,t,change):
    return (((change>>1)<<t) if t+1<n else 0) | (((change&1)<<(t-1)) if t else 0)


def estimate(book,signal,frame):
    weight = distance if frame else int.bit_count
    costs = [weight(x^signal) for x in book]
    low = min(costs)
    return costs.index(low) if costs.count(low)==1 else None


def replay(word,index,frame):
    """Enumerate all paths and faults, caching decisions by visible signal."""
    book = codes(word,1)
    n = len(word)
    faults = [(None,0)] + [(t,h) for t in range(n) for h in
                           ((1,2,3) if frame else (1,2))]
    decisions = {}
    count = 0
    for tape in range(1<<(n+1)):
        obs,_ = run(aligned()[index],word,1,tape)
        for t,h in faults:
            if h:
                obs[t] ^= h
            signal = read(obs,1)
            if signal not in decisions:
                decisions[signal] = estimate(book,signal,frame)
            if decisions[signal]!=index:
                raise ArithmeticError("could not restore table")
            count += 1
            if h:
                obs[t] ^= h
    return count
