"""Independent backward values for the signed reader and the adaptive ceiling."""
from math import comb
from fractions import Fraction as F

BITS = 96
SCALE = 1 << BITS


def solve(seq, n, matched):
    # At balance j, posterior high probability is 7^j/(1+7^j).
    # All arrays below include both parities, read one parity per step.
    size = len(seq)+n
    posterior, prob = {}, {}
    for j in range(size+1):
        odds = 7**j
        posterior[j] = SCALE*odds//(1+odds)
        posterior[-j] = SCALE//(1+odds)
        prob[j] = SCALE*(1+7*odds)//(8*(1+odds))
        prob[-j] = SCALE*(7+odds)//(8*(1+odds))
    v = [posterior[j] for j in range(-size, size+1, 2)]
    for bit in reversed(seq):
        if bit and not matched:
            v.pop()
        else:
            ix = range(-size+1, size, 2)
            if bit:
                v = [((prob[s]+SCALE//8)*v[i]) >> BITS for i, s in enumerate(ix)]
            elif matched:
                v = [(prob[s]*v[i+1]+(SCALE//8)*v[i]) >> BITS for i, s in enumerate(ix)]
            else:
                v = [(prob[s]*(v[i+1]-v[i]) >> BITS)+v[i] for i, s in enumerate(ix)]
        size -= 1
    # Probability rounding affects a bounded expectation by <=1 grid step.
    # A second step covers flooring the update. Both kernels are contractions.
    eps = F(2*len(seq)+1, SCALE)
    mass = [F(comb(n, k)*7**k, 8**n) for k in range(n+1)]
    if matched:
        common = sum(v[i]*p for i, p in enumerate(mass))/SCALE
        return 1-common/2, eps
    high_vote = sum(mass[n//2+1:])
    fixed_agree = high_vote**2+(1-high_vote)**2
    posterior_high = sum(v[i]*(mass[i]+mass[n-i]) for i in range(n//2+1, n+1))/SCALE
    agree = (1-high_vote)+(2*high_vote-1)*posterior_high
    return (1+fixed_agree-agree)/2, eps


def check(seq, n, result):
    for name in ("forward", "reverse", "ceiling"):
        x, e = solve(seq[::-1] if name == "forward" else seq, n, name == "ceiling")
        lower, upper = ((result[name]-1, result[name]) if name == "ceiling"
                        else (result[name]["lower"], result[name]["upper"]))
        factor = 10**12 if name == "ceiling" else 10**15
        if not (lower <= (x+e)*factor and (x-e)*factor <= upper):
            raise ArithmeticError(name+" backward discrepancy")
    return 3
