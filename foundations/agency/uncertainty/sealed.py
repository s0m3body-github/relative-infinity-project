"""A single deterministic respondent to every adaptive input policy in a finite tree."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm
import json

BITS = (0, 1)
GRID = (F(0), F(1, 4), F(1, 3), F(1, 2), F(3, 4), F(1))
PARTS = ["access", "feedback", *[f"grid{i}" for i in range(len(GRID))]]


def gated(p):
    def law(history, action):
        if not history:
            return p
        if history[0][1]:
            return F(action)
        return F(2 if action else 1, 3)
    return law


def loop(p):
    def law(history, action):
        old = history[-1][1] if history else 0
        return 1-p if old ^ action else p
    return law


def prefixes(law, h):
    mass = {(): F(1)}
    for t in range(h):
        for past in [x for x in mass if len(x) == t and mass[x]]:
            for a in BITS:
                p = law(past, a)
                if not 0 <= p <= 1:
                    raise ValueError("invalid probability")
                for b in BITS:
                    mass[past+((a, b),)] = mass[past]*(p if b else 1-p)
    return mass


def check(law, h):
    mass = prefixes(law, h)
    size = lcm(*(w.denominator for w in mass.values()))
    cuts = {}
    for past, prob in mass.items():
        if len(past) < h and prob:
            for a in BITS:
                cuts[past, a] = int(size*mass[past+((a, 0),)])
    policies = 0
    for policy in product(BITS, repeat=(1 << h)-1):
        # The respondent only sees the received question, previous transcript and seed.
        observed = Counter()
        for seed in range(size):
            past, cursor, local = (), 0, seed
            for _ in range(h):
                a = policy[cursor]
                cut = cuts[past, a]
                b = int(local >= cut)
                local -= b*cut
                past += ((a, b),)
                cursor = 2*cursor+1+b
            observed[past] += 1
        # Independently integrate the live law along each policy branch.
        for answers in product(BITS, repeat=h):
            weight, past, cursor = F(1), (), 0
            for b in answers:
                a = policy[cursor]
                p = law(past, a)
                weight *= p if b else 1-p
                past += ((a, b),)
                cursor = 2*cursor+1+b
            if weight*size != observed[past]:
                raise ArithmeticError("policy mismatch")
        policies += 1
    bits = size.bit_length()-1 if size & (size-1) == 0 else None
    return dict(seeds=size, bits=bits, policies=policies)


def access():
    # Two fair emissions. Ordinary tests compare them. A tap compares the first to its ticket.
    counts = Counter()
    for a, b, x, y in product(BITS, repeat=4):
        tape = (x, y)
        for name, live, reset, expose in (("fresh", True, False, False),
                                         ("sealed", False, False, False),
                                         ("rewind", False, True, False),
                                         ("tap", False, False, True),
                                         ("fresh_tap", True, False, True)):
            first = a if live else tape[0]
            second = b if live else tape[0 if reset else 1]
            counts[name] += first == (tape[0] if expose else second)
    return {name: str(F(w, 16)) for name, w in counts.items()}


def probe(key):
    if key == "access":
        return access()
    if key == "feedback":
        return {str(p): check(loop(p), 3) for p in GRID}
    first = GRID[int(key[4:])]
    hist = Counter()
    for second, p, q in product(GRID, repeat=3):
        def law(past, a):
            if not past:
                return second if a else first
            return (p, q)[past[0][1] ^ past[0][0] ^ a]
        row = check(law, 2)
        hist[row["seeds"]] += 1
    return dict(first=str(first), counts=dict(sorted(hist.items())))


if __name__ == "__main__":
    print(json.dumps({key: probe(key) for key in PARTS}, indent=2))
