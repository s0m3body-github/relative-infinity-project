"""Compare a recurrence counter with a bounded-output reader using fair auxiliary bits."""
from fractions import Fraction as F
from itertools import product
from math import fsum, log, log2

LN = log(2)
C = 2/LN


def binary(p):
    return -sum(x*log2(x) for x in (p,1-p) if x)


def lamp(seq):
    # Both counts can saturate at two. seq contains at least two returns.
    seen = [0,0]
    for b in seq:
        seen[b] = min(2,seen[b]+1)
    return int(min(seen)==1)


def repeat(seq):
    first,*rest = seq
    score = F(0)
    for k,b in enumerate(rest,1):
        if b==first:
            break
        score += F(1,k)
    return score


def draw(k,bits):
    """Stop with probability 1/(k+1), using an independent fair stream."""
    while True:
        j = 0
        for _ in range(k.bit_length()):
            j = 2*j+next(bits)
        if j<=k:
            return j==0


def choose(limit,bits):
    if draw(1,bits):
        return 2
    if limit>1 and next(bits):
        for k in range(2,limit+1):
            if draw(k,bits):
                return k+1
    return 0


def observe(limit,bits,returns):
    size = choose(limit,bits)
    return lamp(next(returns) for _ in range(size)) if size else 0


def mix(limit):
    """Exact probability of each nonempty block, including the thinning coin."""
    left = F(1)
    for k in range(1,limit+1):
        if k==2:
            left /= 2
        stop = left/(k+1)
        yield k,stop
        left -= stop


def verify_block(k):
    # Count by Hamming weight without assuming which words the lamp accepts.
    lit = [0]*(k+2)
    for seq in product((0,1), repeat=k+1):
        lit[sum(seq)] += lamp(seq)
    expected = [0]*(k+2)
    expected[1] = expected[k] = k+1
    dist = dict(mix(k))
    # Rejection may consume multiple tries. Count one full attempt.
    n = k.bit_length()
    stops = 0
    for word in product((0,1), repeat=n):
        try:
            stops += int(draw(k,iter(word)))
        except StopIteration:
            pass
    flags = [] if (lit==expected and stops==1 and
                   dist[k]==F(1,(1 if k==1 else 2)*k*(k+1))) else ["histories"]
    return dict(flags=flags,k=k,words=2**(k+1),lit=lit)


def price(limit):
    reads = 1+fsum(.5/k for k in range(2,limit+1))
    coins = 1+.5*(limit>1)+fsum(k.bit_length()*2**k.bit_length()/(k+1)/(2*k)
                              for k in range(2,limit+1))
    eps = 1/((limit+1)*LN)
    p = min(.5,eps)
    return dict(mean=reads,fair=coins,bias_bound=eps,
                lower=max(0,(binary(p)-2*eps)/(p*C)),scale=C,cap=limit+1)


def block(p,limit):
    """Forward probability through the saturated counter, versus first repeat."""
    q = 1-p
    z,o = q,p                       # all zero or all one
    one,zero = p,q                  # exactly one one or exactly one zero
    out = h = 0.
    reads = 2.
    live = 1.
    for k in range(1,limit+1):
        if k==2:
            live *= .5
        end = live/(k+1)
        live -= end
        h += (p*z+q*o)/k
        if k<limit:
            reads += p*z+q*o
        one,zero = one*q+z*p,zero*p+o*q
        z,o = z*q,o*p
        out += end*(one if k==1 else one+zero)
    delta = abs(out*C-h/LN)
    bias = binary(p)-out*C
    cap = 1/((limit+1)*LN)
    flags = []
    if delta>1e-11 or not -1e-11<=bias<=cap+1e-11 or reads>3+1e-11:
        flags.append("probability")
    return dict(flags=flags,p=p,lit=out,bias=bias,discrepancy=delta,reads=reads)


def scan(exponent):
    limit = 1<<exponent
    grid = sorted({0.,1.,.5,.25,.125,.01,1/3,1e-7,1-1e-7}|
                  {min(.5,s/limit) for s in (.05,.1,.2,.3,.4,.5,.75,1,2,4,8)})
    rows = [block(p,limit) for p in grid]
    return dict(flags=[r["p"] for r in rows if r["flags"]],grid=len(grid),
                price=price(limit),worst=max(rows,key=lambda x:x["bias"]),
                deviation=max(t["discrepancy"] for t in rows),
                mean_repeat=max(t["reads"] for t in rows))
