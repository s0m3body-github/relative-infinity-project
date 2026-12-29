"""Exhaustive causal encoding with fixed clock and binary contacts."""
from collections import defaultdict
from functools import lru_cache
from itertools import product

from .contacts import H, SIGNS, RATES, law, score, correlation

GATES = tuple(product(SIGNS, repeat=2))


def gates(memory):
    for first, ask, second in product(GATES, GATES, product(SIGNS, repeat=4 if memory else 2)):
        yield first, ask, second


@lru_cache(None)
def transcripts(program):
    first, ask, second = program
    out = []
    for x, y, u, v in product(SIGNS, repeat=4):
        early = first[int(x > 0)]*u
        late_input = ask[int(early > 0)]*y
        index = 2*int(len(second) == 4 and x > 0)+int(late_input > 0)
        out.append((early, second[index]*v))
    return out


def masses(p, f, r):
    return [law(p, f)[x, y]*law(p, r)[u, v] for x, y, u, v in product(SIGNS, repeat=4)]


def compare(program, difference):
    # The last decoder only observes the two returned signs. Pool before the absolute value.
    grouped = defaultdict(int)
    for record, delta in zip(transcripts(program), difference):
        grouped[record] += delta
    return H+sum(map(abs, grouped.values()))/4


def informed(p, lo, hi, r):
    """Supply F0 and R0 to the final decoder, plus F1*R1."""
    def record(f):
        ans = defaultdict(int)
        for (x, y, u, v), weight in zip(product(SIGNS, repeat=4), masses(p, f, r)):
            ans[x, u, y*v] += weight
        return ans
    return score(record(lo), record(hi))


def search(p, lo, hi):
    flags, shared = [], {}
    counts = [len(list(gates(x))) for x in (False, True)]
    def best(u, v):
        delta = [y-x for x, y in zip(masses(p, lo, u), masses(p, hi, v))]
        output = {}
        for mem, tag in ((False, "bare"), (True, "memory")):
            value, program = max((compare(key, delta), key) for key in gates(mem))
            output[tag] = value
            output[tag+"_circuit"] = program
        return output

    gap = (correlation(p, hi)-correlation(p, lo))/4
    for rate in RATES:
        row = best(rate, rate)
        row["informed"] = informed(p, lo, hi, rate)
        if row["bare"] != H+gap*correlation(p, rate):
            flags.append("current only")
        if not row["memory"] == row["informed"] == H+gap*p:
            flags.append("with memory")
        shared[str(rate)] = row
    swapped = best(hi, lo)
    if swapped["memory"] < H+gap*p:
        flags.append("remote parity")
    return dict(flags=flags, programs=counts, persistent=shared, swapped=swapped)
