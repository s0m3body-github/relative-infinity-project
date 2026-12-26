"""Closed edge integrals of the unequal-mass continuum triangle, evaluated in Decimal."""
from decimal import Decimal as D

PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
M1,M2 = D(".2"),D(".8")
MASS_PAIRS = ((M1,M2),(M2,M1))
STAR = D("2.59951690178")


def atan(x):
    # Half angle for the subthreshold configurations used below.
    t = x/(1+(1+x*x).sqrt())
    term,ans = t,t
    for j in range(1,200):
        term *= -t*t
        old,ans = ans,ans+term/(2*j+1)
        if ans == old:
            return 2*ans
    raise ArithmeticError("arctangent did not converge")


def loop(s):
    v = M1*M1+M2*M2-s
    k = 4*M1*M1*M2*M2-v*v
    if not v<0 or k<=0:
        raise ValueError("outside the chosen subthreshold branch")
    root = k.sqrt()
    l = 2*(PI-atan(root/(-v)))/root
    return l,(2-v*l)/k,k


def vertical(a,q):
    if not q:
        return 1/(a*a)
    r = q/2
    b = (a*a+r*r).sqrt()
    return ((b+r)/a).ln()/(r*b)


def forms(s,q):
    l,lp,k = loop(s)
    y = q*q
    e2 = s+y/4
    trace,total = -l/lp,D(0)
    for a,b in MASS_PAIRS:
        aa,bb = a*a,b*b
        h = vertical(a,q)
        i = ((s+bb-aa)*l+(s+aa-bb+y/2)*h)/((k+bb*y)*lp)
        if a==M1:
            electric = (1-(s+bb-aa)/(2*e2))*i-(l-h)/(2*e2*lp)
        trace += aa*i
        total += i
    return dict(minimal=trace/e2,half=(trace+y*total/4)/e2,electric=electric,
                weighted=y*total/2,trace=trace,energy=e2.sqrt())


def numerator(s,q,xi):
    f = forms(s,q)
    return f["trace"]+xi*f["weighted"]


def bracket(f,lo,hi):
    a,b = f(lo),f(hi)
    if a*b>=0:
        raise ArithmeticError(f"unbracketed {a} {b}")
    for _ in range(152):
        mid = (lo+hi)/2
        test = f(mid)
        if test==0:
            return mid
        if test*a>0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def weak(power):
    binding = D(10)**(-power)
    s = (1-binding)**2
    q0 = D("6.5").sqrt()
    q = bracket(lambda z: numerator(s,z,0),D(2),D(3))
    coefficient = D(0)
    e2 = 1+q0*q0/4
    for a,b in MASS_PAIRS:
        z = (1+b*b-a*a)/(2*e2)
        d = b*b-e2*z*z
        coefficient += a*a*(1-z)*vertical(a,q0)/(2*d)
    coefficient *= q0*(8*M1*M2).sqrt()/(4*PI)
    measured = (q-q0)/binding.sqrt()
    return dict(binding=str(binding),root=str(q),coefficient=str(coefficient),
                measured=str(measured),error=float(abs(measured/coefficient-1)))


def large(inverse):
    xi = D(1)/inverse
    s = D(".98")**2
    l = loop(s)[0]
    offset = sum(((s+b*b-a*a)*l-2*a.ln())/(b*b) for a,b in MASS_PAIRS)
    scale = sum(2/(b*b) for _,b in MASS_PAIRS)
    estimate = (2*l/xi-offset)/scale
    def at(t):
        return numerator(s,t.exp(),xi)
    lo,hi = estimate-D("1e-6"),estimate+D("1e-6")
    root = bracket(at,lo,hi)
    inner = bracket(lambda z: numerator(s,z,xi),D(2),D(3))
    return dict(inverse=inverse,inner=str(inner),outer=str(root.exp()),log_root=str(root),
                estimate=str(estimate),error=float(abs(root-estimate)),signs=[float(at(lo)),float(at(hi))])


def levels():
    ref = loop(D(".98")**2)[0]
    out = []
    for fraction in (D(".99"),D("1.01")):
        s = bracket(lambda x:loop(x)[0]-ref/fraction,D(".94"),D(".98"))
        out.append(dict(s=s,**forms(s,STAR)))
    return out


def interval(data,kind):
    low,high = data
    return ((high[kind]*high["energy"]-low[kind]*low["energy"])/
            (high["energy"]-low["energy"]))
