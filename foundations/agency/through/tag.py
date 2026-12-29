"""Return-path calibration with state-dependent binary maps."""
from collections import Counter
from itertools import product

TYPES = ((1,1,1,1), (-1,-1,-1,-1), (1,-1,1,-1),
         (-1,1,-1,1), (1,-1,-1,1), (-1,1,1,-1))


def answers(f,g):
    # Four commanded histories. Only the single returned bit enters g.
    return tuple(1-2*((g >> (((f >> x) & 1) ^ j)) & 1)
                 for x,j in product((0,1),repeat=2))


def paired(first,second,j):
    return int(first[j] != second[2+j])


def refreshed(options):
    return Counter((p[0],q[2]) for p,q in product(options,repeat=2))


def limits(record, size):
    """Integer endpoints in units of 1/size for empirical sign sums."""
    a,b,c,d = record
    if a+b != c+d or any((x-size) % 2 or abs(x)>size for x in record):
        raise ValueError("outside binary return model")
    low = abs(a-b-c+d)//4
    high = size - abs(a+b+c+d)//4 - abs(a-b+c-d)//4
    if high < low:
        raise ValueError("outside octahedron")
    return low, high


def census(size, shard, stride):
    # Distribute by signed constant coefficient. A frequency row can never
    # occur in two shards. Group using the raw four sign sums.
    groups = {}
    mixtures = 0
    for i in range(size+1):
        for j in range(size-i+1):
            if (i-j) % stride != shard:
                continue
            remaining = size-i-j
            for k in range(remaining+1):
                for l in range(remaining-k+1):
                    r = remaining-k-l
                    for m in range(r+1):
                        weights = i,j,k,l,m,r-m
                        key = tuple(sum(w*y for w,y in zip(weights,col))
                                    for col in zip(*TYPES))
                        groups.setdefault(key, set()).add(r)
                        mixtures += 1
    counts = Counter(rows=len(groups), mixtures=mixtures, point=0, flat=0)
    for row, possible in groups.items():
        low, high = limits(row, size)
        if possible != set(range(low, high+1, 2)):
            raise ArithmeticError(row)
        counts["point"] += low == high
        counts["flat"] += low == 0 and high == size
    return counts
