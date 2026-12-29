"""Open bits among independent fair inputs. Read only the delayed local reply."""
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, fsum, log2, prod


def masks(n, k):
    return (s for s in range(1 << n) if s.bit_count() == k)


def channel(outputs, words, opened):
    """Entropy of a joint output conditioned on all fixed positions."""
    rows = defaultdict(Counter)
    for output, word in zip(outputs, words, strict=True):
        rows[word & ~opened][output] += 1
    return fsum(j * log2(sum(row.values())/j) for row in rows.values()
                for j in row.values()) / len(words)


def direct(outputs, k):
    n = len(outputs).bit_length()-1
    return fsum(channel(outputs, range(len(outputs)), m)
                for m in masks(n, k))/comb(n,k)


def truth(n, code):
    return [(code >> w) & 1 for w in range(1 << n)]


@lru_cache(None)
def cubes(n, k):
    """Represent each constant-stored-input cell by a truth-table bitset."""
    width = 1 << k
    terms = [j**j * (width-j)**(width-j) for j in range(width+1)]
    cells = []
    for m in masks(n, k):
        row = Counter()
        for w in range(1 << n):
            row[w & ~m] += 1 << w
        cells.extend(row.values())
    return width**(width*len(cells)), terms, cells


def compare(outputs):
    """No log approximation in a bound or equality test."""
    n = len(outputs).bit_length()-1
    code = sum(y << i for i, y in enumerate(outputs))
    values = []
    for k in range(n+1):
        num, terms, cells = cubes(n, k)
        den = prod(terms[(code & group).bit_count()] for group in cells)
        values.append((num, den))
    a, b = values[-1]
    low = high = True
    for k, (num, den) in enumerate(values[1:], 1):
        r = comb(n, k)
        below = num**n * b**(k*r) - den**n * a**(k*r)
        above = den * a**r - num * b**r
        if below < 0 or above < 0:
            raise ArithmeticError(code)
        low &= below == 0
        high &= above == 0
    return low, high, values


def history(distance, route, table, word, independent, flip=0):
    """One local launch, ideal clocked links, one remote operation and one reuse.

    The first site's initial word is launched and cleared. Only its receiving
    latch and subsequent binary selector are returned. The replay has a
    separate emitter next to the turnaround. The bypass is a matched delay.
    """
    if distance < 1:
        raise ValueError(distance)
    outbound = [word]+[None]*(distance-1)
    inbound = [None]*distance
    latch, selector = None, 0
    local = [(latch, selector)]
    for _ in range(2*distance+1):
        arrival = outbound.pop()
        outbound.insert(0, None)
        response = None
        if arrival is not None:
            response = {"loop":table[arrival] ^ flip, "unused":table[arrival] ^ flip,
                        "wire":table[arrival], "blocked":0, "replay":table[independent]}[route]
        if latch is not None and route != "unused":
            selector ^= latch
        received = inbound.pop()
        inbound.insert(0, response)
        if received is not None:
            latch = received
        local.append((latch, selector))
    return local
