"""Fixed contact count. Search in floating point, certify in integers."""
from fractions import Fraction as F
from math import comb
from scipy.stats import binom

LIMIT = F(1,100)


def mass(n,x,k):
    """Integer mass strictly over k and exactly at k, with denominator 100^n."""
    term = x**n
    over = 0
    for j in range(n,k,-1):
        over += term
        term = term*j*(100-x)//((n-j+1)*x)
    if term!=comb(n,k)*x**k*(100-x)**(n-k):
        raise ArithmeticError("Integer recurrence")
    return over,term


def audit(n,x,y):
    base = 100**n
    k = int(binom.isf(.01,n,x/100))
    while True:
        over,tie = mass(n,x,k)
        if 100*over>base:
            k += 1
        elif 100*(over+tie)<=base:
            k -= 1
        else:
            break
    r = F(base-100*over,100*tie)
    hit,equal = mass(n,y,k)
    return k,F(over,base),1-F(hit,base),1-(hit+r*equal)/base,r


def locate(x,y):
    def feasible(n):
        k = int(binom.isf(.01,n,x/100))
        r = (.01-binom.sf(k,n,x/100))/binom.pmf(k,n,x/100)
        return binom.cdf(k,n,y/100)-r*binom.pmf(k,n,y/100)<=.01
    u,v = 0,1
    while not feasible(v):
        u,v = v,v*2
    while v>u+1:
        j = (u+v)//2
        if feasible(j):
            v = j
        else:
            u = j
    return v


def scaled(v):
    return int(10**12*v)


def design(v,error):
    x,y = 50+error,v-error
    if y<=x:
        return dict(possible=False,lower=y,upper=x,flags=[])
    n = locate(x,y)
    before = audit(n-1,x,y)
    point = audit(n,x,y)
    if not (before[3]>LIMIT>=point[3] and point[1]<=LIMIT and 0<=point[4]<1):
        raise ArithmeticError("Uncertified locator")
    t,exact = n,point
    while exact[2]>LIMIT:
        t += 1
        exact = audit(t,x,y)
    # A mode chosen once. The classical component is deliberately identical
    # to the unperturbed half-pass alternative throughout the block.
    bound = (1-LIMIT)*F(200-2*v,100)
    return dict(possible=True,lower=y,upper=x,n=n,k=point[0],r=scaled(point[4]),
                beta_before=scaled(before[3]),beta=scaled(point[3]),
                strict_n=t,strict_over=exact[0],alpha_strict=scaled(exact[1]),
                beta_strict=scaled(exact[2]),mixture_floor=str(bound),flags=[])


def adaptive(n,x,y):
    """State-dependent conditional means over all short binary histories."""
    k,a,b,rb,r = audit(n,x,y)
    answers = []
    for side in (0,1):
        mass_by_record = {():F(1)}
        for _ in range(n):
            new = {}
            for history,w in mass_by_record.items():
                change = ((sum(history)+2*len(history))%4)
                p = F(y+change if side else x-change,100)
                new[history+(1,)] = w*p
                new[history+(0,)] = w*(1-p)
            mass_by_record = new
        answers.append(sum(w*(1 if sum(h)>k else r if sum(h)==k else 0)
                           for h,w in mass_by_record.items()))
    return answers[0]<=LIMIT and 1-answers[1]<=rb
