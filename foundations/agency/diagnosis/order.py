"""Compute costs for every command word from products of calibrated contrasts."""
from fractions import Fraction as F

from ..calibration.reset import readings
from ..calibration.policy import REST


def signed_sums(columns):
    """Expand over all orientation choices, negating selected linear terms."""
    stride = 1
    while stride < len(columns):
        for start in range(0, len(columns), 2*stride):
            for i in range(start, start+stride):
                a, b = columns[i], columns[i+stride]
                columns[i], columns[i+stride] = a+b, a-b
        stride *= 2


def scores(mode, u, p, times):
    """Eliminate decisions from the end of the observation tree, after summing replies."""
    counts = [(v, (x-y)//2) for _, (x, y, v) in readings(mode)]
    n, d = u.numerator, u.denominator
    w, q = p.numerator, p.denominator
    size = 1 << len(times)
    exponent = 2*times[-1]
    weight = [n**j*d**(exponent-j) for j in range(exponent+1)]
    ci, ce = [0]*size, [0]*size
    ci[0] = ce[0] = 2*weight[0]
    for mask in range(1, size):
        t = [slot for i, slot in enumerate(times) if mask & (1 << i)]
        if len(t) % 2 == 0:
            length = sum(b-a for a, b in zip(t[::2], t[1::2]))
            ci[mask] = weight[len(t)]
            ce[mask] = weight[2*length]
    scale = 2*weight[0]*REST**len(times)
    fixed = [0]*size
    masses = [0]*size

    def fold(polynomial, depth):
        if depth == len(times):
            i = [a*b for a, b in zip(ci, polynomial)]
            e = [a*b for a, b in zip(ce, polynomial)]
            signed_sums(i)
            signed_sums(e)
            if min(i) < 0 or min(e) < 0:
                raise ArithmeticError("negative mass")
            v = [max(w*a, (q-w)*b) for a, b in zip(i, e)]
            for j, a in enumerate(v):
                fixed[j] += a
                masses[j] += w*i[j]+(q-w)*e[j]
            return v
        totals = [0]*(2 << depth)
        for avg, contrast in counts:
            new = [avg*a for a in polynomial]+[contrast*a for a in polynomial]
            for j, a in enumerate(fold(new, depth+1)):
                totals[j] += a
        half = 1 << depth
        return [max(a, b) for a, b in zip(totals, totals[half:])]

    adaptive, = fold([1], 0)
    if set(masses) != {q*scale}:
        raise ArithmeticError("mixture")
    index = fixed.index(max(fixed))
    return dict(positive=F(fixed[0], q*scale), fixed=F(max(fixed), q*scale),
                word="".join(str((index >> i) & 1) for i in range(len(times))),
                adaptive=F(adaptive, q*scale))
