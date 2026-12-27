"""Four ports. Each machine word contains 16 independently prepared worlds."""
from functools import lru_cache

INPUT = tuple(sum(((word >> i) & 1) << word for word in range(16)) for i in range(4))
ONES = 0xffff


def run(right, left, delay, *, initial=INPUT, kind="cell", bridge="live",
        pause=0, flip=None, driven=False, traffic=None):
    """Read each port locally, clocking the packets for six launches plus delivery."""
    if (kind not in ("cell","chain") or bridge not in ("live","twice","self")
            or delay not in range(1,5) or not 0 <= right < 64 or not 0 <= left < 64
            or len(initial)!=4 or pause<0):
        raise ValueError("Invalid circuit")
    end = 5+delay
    cells = [list(initial)] + [[0]*4 for _ in range(end)]
    # Only the arriving end of the delay line is accessible to the target gate.
    pipes = [[0]*(delay-1) for _ in range(2)]
    reads, spent = [], []
    t = 0
    for tick in range(end+pause+1):
        if 2 <= tick < 2+pause:
            continue
        slot = 0 if kind == "cell" else t
        current = cells[slot]
        if flip and flip[0]==t:
            cells[slot if flip[2]=="logical" else 0][flip[1]] ^= ONES
        question = [ONES*((i+t*t+t//2)%2) for i in range(4)]
        action = [a^u for a,u in zip(current,question)]
        reads.append(tuple(a^u for a,u in zip(action,question)))
        if t==end:
            break
        # The two exterior links carry the other bit within the pair.
        incoming = [current[1],current[0],current[3],current[2]]
        arrivals = []
        for j,(mask,src,dst) in enumerate(((right,1,2),(left,2,1))):
            launch = (mask >> t) & 1
            source = dst if bridge=="self" else src
            packet = current[source] if launch else 0
            pipes[j].append(packet)
            delivered = pipes[j].pop(0)
            arrivals.append(delivered)
            incoming[dst] ^= delivered
            if bridge=="twice":
                incoming[dst] ^= delivered
            if traffic is not None and launch:
                traffic.append((tick,source,dst,packet,2 if bridge=="twice" else 1))
        goal = [ONES*int(driven and (3*i+t)%5<2) for i in range(4)]
        reply = [a^b^g for a,b,g in zip(incoming,question,goal)]
        errors = [a^b for a,b in zip(action,reply)]
        # A fresh successor first copies the logical bit, then flips on error.
        dest = cells[slot+1] if kind=="chain" else current
        for i in range(4):
            if kind=="chain":
                dest[i] ^= current[i]
            dest[i] ^= errors[i]
        spent.append((action,reply,errors,arrivals))
        t += 1
    return tuple(reads)


def partitions(mask):
    """All partitions into nonempty blocks. First block contains the low port."""
    if not mask:
        yield ()
        return
    low = mask & -mask
    for first in range(low,mask+1):
        if first & low and first & mask == first:
            for tail in partitions(mask^first):
                yield (first,)+tail


ALL = tuple(partitions(15))


def supports(record):
    # Fit on five trials only. Bit 1<<i indexes a single input pulse.
    return tuple(sum((((v >> (1<<i))^v)&1)<<i for i in range(4)) for v in record)


@lru_cache(None)
def compatible(edges):
    return frozenset(p for p in ALL if all(
        not (edges[i] & ~block) for block in p for i in range(4) if (block>>i)&1))


def infer(record):
    return compatible(supports(record))


def history(records):
    return frozenset(ALL).intersection(*(infer(row) for row in records))


@lru_cache(None)
def determined(word, block):
    # Challenge the fit with the complete truth table, without assuming additivity.
    return all((word>>x & 1)==(word>>(x&block) & 1) for x in range(16))


@lru_cache(None)
def direct(record):
    return frozenset(p for p in ALL if all(
        determined(word,block) for block in p for i,word in enumerate(record)
        if (block>>i)&1))


def relabel(record, permutation):
    """Rename sources and destinations consistently without telling the fitter."""
    words = [sum(((x>>j)&1)<<old for j,old in enumerate(permutation)) for x in range(16)]
    return tuple(sum(((record[i]>>old)&1)<<j for j,old in enumerate(words))
                 for i in permutation)
