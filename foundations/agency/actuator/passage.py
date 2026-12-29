"""Distribution of the duration of K independent two-sided first passages."""
from fractions import Fraction as F
from .scale import TARGET, fixed


def terms(j,k,h,n):
    # Roots of x² - x + (64-j²)t. D_h is the sum of their h-th powers.
    a,b = [2],[1]
    for _ in range(1,h):
        c = b+[0]*(1+len(a)-len(b))
        for i,v in enumerate(a):
            c[i+1] -= (64-j*j)*v
        a,b = b,c

    # Logarithmic differentiation of D_h(t)^(-k). Include the signed exit weight.
    seq = [((8+j)**h-(8-j)**h)**k]
    prev = 0
    for m in range(1+(n-k*h)//2):
        if m:
            num = -sum(b[i]*(m+(k-1)*i)*seq[m-i] for i in range(1,min(m+1,len(b))))
            z,rem = divmod(num,m)
            if rem or z<0:
                raise ArithmeticError("passage weights")
            seq.append(z)
        prev = (prev<<8)+seq[m]
        steps = k*h+2*m
        yield steps,prev,1<<(4*steps)


def stopped(j,k,h,n):
    result = F(0)
    for _,a,b in terms(j,k,h,n):
        result = F(a,b)
    return result


def certify(j,k,old):
    # Optimize the common integer threshold with a fair guess upon timeout.
    best = old["sufficient"]+1
    answer = {}
    h = 1
    while k*h<best:
        u,v = (8+j)**h,(8-j)**h
        if F(u-v,u+v)**k>TARGET:
            for n,a,b in terms(j,k,h,best-1):
                if a>b:
                    raise ArithmeticError("bias")
                if 5*a>=4*b:
                    best = n
                    answer = dict(level=h,slots=n,saving=old["fixed"]-n,
                                  achieved_ppb=(a+b)*500000000//b,
                                  best_fixed_ppb=(1+fixed(j,k,n))*500000000//1)
                    break
        h += 1
    if not answer:
        raise ArithmeticError("missing moment certificate")
    return answer
