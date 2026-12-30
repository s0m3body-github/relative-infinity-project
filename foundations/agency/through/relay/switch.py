"""Allow the local and outward signs to change between gate contacts."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product

from .cut import run, settings
from .word import populations

PAIRS = ((0, 0), (0, 1), (0, 2), (1, 2))


def pointer(abc, width):
    total = 0
    for schedule in product(PAIRS, repeat=width):
        parity = 0
        for t, (left, right) in enumerate(schedule):
            parity ^= ((abc[left] ^ abc[right]) >> t) & 1
        total += 1-2*parity
    return Fraction(total, 4**width)


@lru_cache(maxsize=256)
def contact(gate, x, selected):
    i, j = settings(x)[selected]
    return run(i, j, 2, gate, 1)[-1]


def trajectory(row, x, commands, latch):
    """The meter knows what it requested even when a latch ignores it."""
    word = 0
    for t, command in enumerate(commands):
        gate = sum(((w >> t) & 1) << j for j, w in enumerate(row))
        bit = contact(gate, x, commands[0] if latch else command)
        word |= (bit ^ (command == 0)) << t
    return word


def occupants(width, x):
    answers = []
    for group in populations(width):
        frequencies = Counter(group)
        totals = Counter()
        for sequence in product(range(3), repeat=width):
            observed = Counter()
            for row, multiplicity in frequencies.items():
                observed[trajectory(row, x, sequence, False)] += multiplicity
            if len(observed) != 2**width or len(set(observed.values())) != 1:
                raise ArithmeticError("single sequence can discriminate")
        for pairs in product(PAIRS, repeat=width):
            left, right = zip(*pairs)
            for latch, condition in [(False, "switch"), (True, "latched")]:
                signed = lsum = rsum = 0
                for row, multiplicity in frequencies.items():
                    a = trajectory(row, x, left, latch)
                    b = trajectory(row, x, right, latch)
                    la = 1 - 2*(a.bit_count() % 2)
                    rb = 1 - 2*(b.bit_count() % 2)
                    signed += multiplicity*la*rb
                    lsum += multiplicity*la
                    rsum += multiplicity*rb
                totals[condition] += signed
                if not latch:
                    totals["redrawn"] += lsum*rsum
                    if len(set(pairs)) == 1:
                        totals["reused"] += signed
        answers.append({k: Fraction(v, (4 if k == "reused" else 4**width)
                                    * len(group)**(2 if k == "redrawn" else 1))
                        for k, v in totals.items()})
    return answers


def natural(width):
    """Compute entropy from output multiplicities in each known circuit."""
    m = 1 << width
    channels = [Counter((row[0], row[3]) for row in group) for group in populations(width)]
    if channels[0] != channels[1]:
        raise ArithmeticError("different unsplit channels")
    n = sum(channels[0].values())
    repeated = fresh = 0
    for (a, c), multiplicity in channels[0].items():
        outputs = Counter((a & ~word) | (c & word) for word in range(m))
        if len(set(outputs.values())) != 1 or len(outputs) != 1 << (a ^ c).bit_count():
            raise ArithmeticError("input histories")
        repeated += multiplicity*(len({a, c})-1)
        fresh += multiplicity*(len(outputs).bit_length()-1)
    if Fraction(repeated, n) != 1-Fraction(2, 3*(m-1)):
        raise ArithmeticError("single source")
    if Fraction(fresh, n) != width*(1-Fraction(m, 3*(m-1))):
        raise ArithmeticError("refreshed source")
    return dict(width=width, repeated=str(Fraction(repeated, n)), fresh=str(Fraction(fresh, n)),
                diagonal_tables=len(channels[0]), rows=n)
