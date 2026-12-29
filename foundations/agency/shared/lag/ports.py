"""Fixed Boolean gates. The high bit denotes A and the low bit B."""
from collections import Counter
from itertools import product

ISOLATED = (0,1,2,3)
CROSS = (0,2,1,3)
SORT = (0,1,1,3)
COPY = (0,0,3,3)


def aligned():
    return [(0,x,y,3) for x,y in product(range(4),repeat=2)]


def table(n,flips,base=None):
    """Choose one of the opposite words at each mixed input."""
    last = (1<<n)-1
    if base is None:
        base = range(last+1)
    return (0, *(base[i] ^ (last * (flips >> (i-1) & 1)) for i in range(1,last)), last)


def channels(gate,zero=1,one=1):
    """Unnormalized masses of the two observable outputs at each input."""
    last = len(gate)-1
    return tuple(tuple(sorted(((v,zero),(last^v,one)))) for v in gate)


def tap(gate):
    # Independent upstream changes to individual wires entering A alone.
    # B sees 00. The synchronous disturbance drops out of output parity.
    return tuple(((gate[x]>>1) ^ gate[0]) & 1 for x in range(4)) + tuple(
        ((gate[0]>>1) ^ gate[x]) & 1 for x in range(4))


def essential(gate):
    """For each input bit, mark every output it can change at fixed noise."""
    effects = []
    for i in range(len(gate).bit_length()-1):
        affected = 0
        for x,y in enumerate(gate):
            affected |= y ^ gate[x ^ (1<<i)]
        effects.append(affected)
    return tuple(effects)


def monotone(gate):
    return all(not y & ~gate[x | (1<<j)]
               for x,y in enumerate(gate) for j in range(len(gate).bit_length()-1))


def synchrony(gate,commands,rounds):
    hist = Counter()
    for source in range(1<<rounds):
        m = 0
        path = []
        for j in range(rounds):
            x = m ^ (2*((commands >> j)&1))
            m = gate[x] ^ (3*((source >> j)&1))
            path.append(m)
        hist[tuple(path)] += 1
    return hist
