"""One probe opportunity, one completed sign. Physical delivery is separate."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


class Scan:
    """No route label, sample count, or knowledge of future tests."""
    def __init__(self, m, e=0):
        if m < 1 or e < 0:
            raise ValueError((m,e))
        self.m, self.limit = m, e+1
        self.port = 0
        self.counts = [0,0]

    @property
    def excluded(self):
        return self.port == self.m

    def ingest(self, sign):
        if sign not in (0,1):
            raise ValueError(sign)
        if not self.excluded:
            self.counts[sign] = min(self.limit, self.counts[sign]+1)
            if min(self.counts) == self.limit:
                self.counts = [0,0]
                self.port += 1


def law(m, e, horizon):
    """Integer first passage counts via a rational generating function."""
    start = 2*e+2
    # A(z) = sum 2*binom(start+j-1,e)*z^j = P(z)/(1-z)^(e+1).
    p = [sum((-1)**i * comb(e+1,i) * 2 * comb(start+j-i-1,e)
             for i in range(j+1)) for j in range(e+1)]
    # For B=A^m we have (1-z) P B' = m ((1-z) P' + (e+1) P) B.
    p.append(0)
    b = [p[0]**m]
    out = [F(1)] * min(horizon+1,m*start)
    hits = 0
    for j in range(horizon+1-m*start):
        if j:
            x = sum((m*(i*p[i]+(e+2-i)*p[i-1])-(j-i)*(p[i]-p[i-1]))*b[j-i]
                    for i in range(1,min(j,e+1)+1))
            q,r = divmod(x,p[0]*j)
            if r or q < 0:
                raise ArithmeticError((m,e,j))
            b.append(q)
        hits = 2*hits+b[j]
        out.append(1-F(hits,1<<(j+m*start)))
    return out


def fixed(m,e,t):
    """Balanced allocation with every probe specified at preparation."""
    def done(n):
        if n<2*e+2:
            return F(0)
        return 1-F(2*sum(comb(n,k) for k in range(e+1)),1<<n)
    q,r = divmod(t,m)
    return 1-done(q)**(m-r)*done(q+1)**r


@lru_cache(maxsize=None)
def remaining(state, t):
    """Best possible survival count over an unrestricted feedback tree."""
    if not state:
        return 0
    if not t or sum(sum(pair) for pair in state)>t:
        return 1<<t
    values = []
    for i,port in enumerate(state):
        score = 0
        for sign in (0,1):
            trial = list(port)
            trial[sign] = max(0,trial[sign]-1)
            rest = list(state)
            rest.pop(i)
            if any(trial):
                rest.append(tuple(sorted(trial)))
            score += remaining(tuple(sorted(rest)),t-1)
        values.append(score)
    return min(values)


def optimal(m,e,t):
    return F(remaining(((e+1,e+1),)*m,t),1<<t)
