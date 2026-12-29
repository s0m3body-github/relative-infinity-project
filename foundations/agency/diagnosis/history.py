"""Identify the cause from a clocked sequence of surviving calibration records."""
from fractions import Fraction as F
from functools import lru_cache

from ..calibration.policy import kernel, TEST, REST
from ..calibration.reset import B, HALF, readings
from ..reliance.channel import CORRECT, EVENT
from .route import relay


def compile_tree(mode, u, p, gaps, adaptive):
    """Integer masses under both signs of I and E, plus common redrawn mass."""
    w, d = p.numerator, p.denominator
    n, m = u.numerator, u.denominator
    factors = tuple((n**(2*g), m**(2*g)) for g in gaps)

    @lru_cache(None)
    def visit(t, a, b, x, y, z):
        if t == len(gaps):
            left, right = w*(a+b+z), (d-w)*(x+y+z)
            return max(left, right), "I" if left >= right else "E"
        r, s = factors[t]
        stay, flip = s+r, s-r
        h, k = stay*x+flip*y, stay*y+flip*x
        best = -1
        for direction in range(1+adaptive):
            total = 0
            edges = {}
            for letter, (v, q, j) in kernel(TEST, direction, True, mode):
                c = (m-n)*j
                val, edges[letter] = visit(t+1, 2*s*a*(n*v+c), 2*s*b*(n*q+c),
                                           m*h*v, m*k*q, 2*s*m*z*j)
                total += val
            if total > best:
                best = total
                node = direction, edges
        return best, node

    count, record = visit(0, 1, 1, 1, 1, 2)
    visit.cache_clear()
    scale = 4*d
    for _, s in factors:
        scale *= 2*s*m*REST
    return F(count, scale), record


def paths(mode, u, gaps, tree, preset):
    """Separate replay via odd and even sign products. No Bellman masses."""
    def walk(t, node, key, new, pos, neg, even, odd):
        if t == len(gaps):
            yield key, node, (pos+neg+2*new)/4, (even+new)/2
            return
        sense, children = node
        carry = odd*u**(2*gaps[t])
        for letter, (a, b, j) in readings(mode, sense, preset):
            m, c = F(j, REST), F(a-b, 2*REST)
            yield from walk(t+1, children[letter], key+letter, new*m,
                            pos*(m+u*c), neg*(m-u*c), even*m+carry*c, carry*m+even*c)
    yield from walk(0, tree, "", F(1), F(1), F(1), F(1), F(0))


def score(mode, u, p, gaps, adaptive):
    val, tree = compile_tree(mode, u, p, gaps, adaptive)
    for sense in (0, 1):
        if readings(mode, sense) != readings(mode, sense, True):
            raise ArithmeticError("preset")
    total = hit = F(0)
    for _, action, a, b in paths(mode, u, gaps, tree, adaptive):
        total += p*a + (1-p)*b
        hit += p*a if action == "I" else (1-p)*b
    if total != 1 or hit != val:
        raise ArithmeticError("history")
    return val


def posterior_change(mode, u):
    """Decrease in mean squared prediction error from seeing the middle symbol."""
    def risk(gaps):
        _, tree = compile_tree(mode, u, HALF, gaps, False)
        return sum(a*b/(2*(a+b)) for _, _, a, b in paths(mode, u, gaps, tree, False))
    return risk((0, 2))-risk((0, 1, 1))


def delivery(accuracy, u, slots):
    """Whichever sleeve was chosen, an unprotected fault has the same error law."""
    return EVENT*B**slots*(accuracy*CORRECT + (1-accuracy)*relay(u, "I", "E"))


def history(mode, u, p, slots):
    gaps = (0,)+(1,)*(slots-1)
    ends = score(mode, u, p, (0, slots-1), True)
    fixed = score(mode, u, p, gaps, False)
    active = score(mode, u, p, gaps, True)
    baseline = delivery(max(p, 1-p), u, slots)
    v = delivery(active, u, slots)
    g = delivery(ends, u, slots)
    return dict(edges=ends, fixed=fixed, adaptive=active, birth=v,
                lift=float(v-g), setup=float(1-g/v), vs_zero=float(1-baseline/v),
                loads=sum(B**i for i in range(slots)), edge_loads=1+B**(slots-1))
