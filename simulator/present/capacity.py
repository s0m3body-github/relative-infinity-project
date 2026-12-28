"""A single indivisible grant across two sites. Only the local records are readable."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


@dataclass(frozen=True)
class Policy:
    alone_left: F
    alone_right: F
    both_left: F
    both_right: F

    def __post_init__(self):
        if (not all(0 <= p <= 1 for p in (self.alone_left, self.alone_right,
                                         self.both_left, self.both_right))
                or self.both_left+self.both_right > 1):
            raise ValueError("invalid single-unit allocation")

    @property
    def reliable(self):
        return min(self.alone_left, self.alone_right)

    @property
    def leak(self):
        return max(abs(self.alone_left-self.both_left),
                   abs(self.alone_right-self.both_right))

    @property
    def exposed(self):
        # If both sites learn which site owns priority in advance, a site
        # without priority can experience the full switch. Degenerate priority
        # already allows the same switch on the losing side.
        if self.alone_left == self.alone_right == self.both_left+self.both_right == 1:
            return 1
        raise ValueError("requires work-conserving priority")


def priority(left):
    return Policy(1, 1, left, 1-left)


def envelope(delta):
    if not 0 <= delta <= 1:
        raise ValueError("invalid tolerance")
    p = min(1, F(1, 2)+delta)
    return Policy(p, p, F(1, 2), F(1, 2))


def frontier(n):
    """Integer counts. Include unspent capacity, asymmetric laws and all marginals."""
    worst = [-1]*(n+1)
    tested = 0
    for a, b in product(range(n+1), repeat=2):
        for p in range(n+1):
            for q in range(n+1-p):
                leak = max(abs(a-p), abs(b-q))
                worst[leak] = max(worst[leak], min(a, b))
                tested += 1
    for d in range(1, n+1):
        worst[d] = max(worst[d], worst[d-1])
    return dict(denominator=n, tested=tested, worst=worst)


def allocate(request, owner, distance, causal):
    """An early authorized token or a reply after both requests meet at the midpoint."""
    if distance <= 0 or owner not in (0, 1) or tuple(request) not in tuple(product((0, 1), repeat=2)):
        raise ValueError("invalid arbiter")
    reserved = tuple(int(i == owner and request[i]) for i in range(2))
    if not causal:
        return dict(early=reserved, reply=0., final=reserved)
    arrival = distance/2
    winner = owner if request[owner] else 1-owner
    final = tuple(int(i == winner and request[i]) for i in range(2))
    return dict(early=(None, None), reply=arrival+distance/2, final=final)


def tv(a, b):
    """Total variation of two finite distributions with equally weighted atoms."""
    x, y = Counter(a), Counter(b)
    return sum(abs(F(x[k], len(a))-F(y[k], len(b))) for k in x.keys() | y.keys())/2


def masked():
    # A hypothetical nonlocal device emits one bit at each port. Its fresh
    # internal pad has no external copy in the first two comparisons.
    bits = range(2)

    def pairs(first, x, y):
        return [(r, r ^ (first & x & y)) for r in bits]

    local = joint = exposed = 0
    for first, fixed in product(bits, repeat=2):
        for side in bits:
            trials = [pairs(first, fixed, s) if not side else pairs(first, s, fixed)
                      for s in bits]
            records = [[out[side] for out in trial] for trial in trials]
            local = max(local, tv(*records))
            copied = [list(enumerate(t)) for t in records]
            exposed = max(exposed, tv(*copied))
        joint = max(joint, tv(pairs(0, fixed, 1), pairs(1, fixed, 1)))
    return {k: int(v) for k, v in dict(local=local, joint=joint, with_copy=exposed).items()}
