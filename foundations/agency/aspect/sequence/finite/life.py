"""Write a new sign into a used counter, then disconnect every external writer."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

from .cap import q, z, leak, passive


CAPS = (2, 4, 6, 8, 10, 12, 16, 20, 24, 32)
RATES = dict(none=F(0), eighth=F(1, 8), quarter=F(1, 4), edge=F(3, 7), half=F(1, 2))
PARTS = [f"{rate}-{k}" for k in CAPS for rate in RATES]
UNIT = 10**14


def hitting(k, r):
    # h_i - h_(i+1) = [1 + (1-p_i) (h_(i-1)-h_i)] / p_i
    diff = F(0)
    out = []
    for s in range(-k, k):
        p = r + (1-r)*q(s)
        diff = (1+(1-p)*diff)/p
        out.append(diff)
    out.append(F(0))
    for j in range(len(out)-2, -1, -1):
        out[j] += out[j+1]
    return out


def allowance(k, r, length, gap, n):
    # Markov for time to +K. Charge passive leakage even on further forced slots.
    miss = sum(F(comb(n, i)*7**i, 8**n) for i in range(n//2+1))
    return min(F(1), hitting(k, r)[0]/length + 1-z(k) + (length+gap+n)*leak(k) + miss)


def apply(row, mat, bits):
    # Nonnegative row times matrix stored as its columns. Never renormalize.
    return tuple(sum(x*y for x, y in zip(row, col)) >> bits for col in mat)


def powers(k, r, bits, count):
    scale = 1 << bits
    rows = []
    for i in range(2*k+1):
        p = r+(1-r)*q(i-k)
        row = [0]*(2*k+1)
        row[min(2*k, i+1)] += int(scale*p)
        row[max(0, i-1)] += int(scale*(1-p))
        rows.append(row)
    for t in range(count):
        cols = tuple(zip(*rows))
        yield cols
        if t+1 < count:
            rows = [apply(row, cols, bits) for row in rows]


def propagate(k, r, bits, inputs):
    # Many durations and starting distributions use the same squares.
    vectors = {key: v for key, (v, _) in inputs.items()}
    for j, matrix in enumerate(powers(k, r, bits, max(n.bit_length() for _, n in inputs.values()))):
        for key, (_, length) in inputs.items():
            if length >> j & 1:
                vectors[key] = apply(vectors[key], matrix, bits)
    return vectors


@lru_cache(None)
def terminal(k, n, bits):
    if n < 1 or n % 2 == 0:
        raise ValueError("use an odd terminal block")
    # Backward lower probability of a positive majority for each initial count.
    size = 2*k+1
    scale = 1 << bits
    up = [int(q(i-k)*scale) for i in range(size)]
    down = up[::-1]
    v = [[scale*int(j > n//2)]*size for j in range(n+1)]
    for left in range(n, 0, -1):
        v = [[(up[i]*v[j+1][min(size-1, i+1)]+down[i]*v[j][max(0, i-1)]) >> bits
              for i in range(size)] for j in range(left)]
    return v[0]


def compute(k, r, cases, n, bits):
    scale = 1 << bits
    inputs = {(s, length): (tuple(scale*int(i == s) for i in range(-k, k+1)), length)
              for s, length, _ in cases.values()}
    after = propagate(k, r, bits, inputs)
    late = propagate(k, 0, bits, {name: (after[s, length], gap)
                                   for name, (s, length, gap) in cases.items()})
    yes = terminal(k, n, bits)
    out = {}
    for key, law in late.items():
        low, complement = apply(law, (yes, yes[::-1]), bits)
        if low+complement > scale:
            raise ArithmeticError("excess mass")
        out[key] = F(low, scale), 1-F(complement, scale)
    return out


def read(k, r, s, length, gap, n, bits):
    return compute(k, r, {0: (s, length, gap)}, n, bits)[0]


def trial(part):
    name, size = part.split("-")
    k = int(size)
    r = RATES[name]
    n, length, gap = 2*k+1, 3**k, 4**k
    cases = dict(short=(-k, 3**k//2**k, gap), now=(-k, length, 0),
                 adverse=(-k, length, gap), aligned=(k, length, gap),
                 expired=(-k, length, 14**k), kept=(k, 0, length+gap))
    fine = compute(k, r, cases, n, 224)
    check = compute(k, r, cases, n, 192)
    # From a common old sign, average over the two independent commands.
    fine["common"] = tuple((x+y)/2 for x, y in zip(fine["adverse"], fine["aligned"]))
    check["common"] = tuple((x+y)/2 for x, y in zip(check["adverse"], check["aligned"]))
    result = {}
    for key, (lo, hi) in fine.items():
        a, b = check[key]
        if max(lo, a) > min(hi, b) or b-a > F(1, UNIT):
            raise ArithmeticError("enclosures")
        result[key] = [int(lo*UNIT), -int((-hi*UNIT)//1)]
    floor = 1-allowance(k, r, length, gap, n)
    if fine["adverse"][1] < floor or (not r and not fine["common"][0] <= F(1, 2) <= fine["common"][1]):
        raise ArithmeticError("analytical control")
    # Check every first-step equation, including the reflection at -K.
    h = hitting(k, r)
    for i in range(2*k):
        p = r+(1-r)*q(i-k)
        if h[i] != 1+p*h[i+1]+(1-p)*h[max(0, i-1)]:
            raise ArithmeticError("mean")
    return dict(intervals=result, mean=float(h[0]), guaranteed=int(floor*UNIT),
                passive_upper=-int((-passive(k, length+gap+n)*UNIT)//1))


def review(rows):
    for k in CAPS:
        group = [rows[f"{key}-{k}"] for key in RATES]
        for x, y in zip(group, group[1:]):
            if x["mean"] <= y["mean"]:
                raise ArithmeticError("no monotone speedup")
            for key, (lo, _) in x["intervals"].items():
                if lo > y["intervals"][key][1]:
                    raise ArithmeticError("violated monotonicity")
    return dict(rates=list(RATES), caps=list(CAPS), scale=UNIT)
