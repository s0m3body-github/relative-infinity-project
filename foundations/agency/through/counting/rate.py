"""Bounds in bits of joint return loss, with explicit controls at finite sizes."""
from math import comb,log1p,log2,log,sin,pi,fsum,isqrt
from fractions import Fraction as F
from .window import cap


def layout(n,b):
    if b<0 or 2*b>=n:
        raise ValueError("two endpoints must be separated")
    d = n-2*b
    size,extra = divmod(b,d)
    return [(2*size+1,d-extra)]+([(2*size+3,extra)] if extra else [])


def block_loss(n):
    if n<1 or n%2==0:
        raise ValueError("odd block length required")
    # Each of the m angles contributes one factor cos^2, already squared.
    return -((n+1)//2)*log1p(-sin(pi/(2*(n+1)))**2)/log(2)


def loss(a,b):
    if a*2>b:
        return -log1p((a-b)/b)/log(2)
    return log2(b)-log2(a)


def envelope(n,b):
    shape = layout(n,b)
    d = n-2*b
    count = volume = 1
    for i in range(b):
        count = count*(n-i)//(i+1)
        volume += count
    ceiling = cap(n,b)
    ball = F(volume,1<<n)
    serial = fsum(k*block_loss(s) for s,k in shape)
    upper = loss(ceiling.numerator,ceiling.denominator)
    # Exact recovery for b=0 follows from the reflection swap on the last differing bit.
    if b==0:
        upper = float(n)
    lower = loss(volume,1<<n)
    best = min(lower,serial)
    x = b/n
    rate = 1+x*log2(x)+(1-x)*log2(1-x) if x else 1.
    error = max(0.,upper-best,best-upper-log2(n+1),serial-pi*pi*d*d/(4*log(2)*n))
    if ball>ceiling or count!=comb(n,b):
        raise ArithmeticError("integer comparison")
    return dict(n=n,b=b,d=d,shape=shape,necessary_bits=upper,ball_bits=lower,
                serial_bits=serial,rate=rate,ratio_to_scale=[upper*n/d**2,best*n/d**2],
                best="ball" if lower<=serial else "blocks",error=error)


def screen(n):
    if n<=128:
        bs = range((n+1)//2)
    else:
        bs = {0,1,n//16,n//8,n//4,3*n//8,(n-1)//2}
        bs.update((n-d)//2 for d in (2,4,8,isqrt(isqrt(n)),isqrt(n)//2,isqrt(n),
                                      2*isqrt(n),4*isqrt(n),isqrt(n*isqrt(n))))
    rows = [envelope(n,b) for b in sorted(bs)]
    return dict(n=n,flags=[r["b"] for r in rows if r["error"]>1e-10],rows=rows)
