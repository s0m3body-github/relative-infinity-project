"""Stationary transfer, material response, and static light paths. G = c = 1."""
from decimal import Decimal as D, localcontext
import math
from scipy.optimize import brentq

NAMES = ("once1","fixed1","limit","once2","every2","fixed2","once4","every4",
         "fixed4","once8","every8","fixed8","once64","every64","fixed64")
REUSE = {"once1":"one/harmonic","fixed1":"one/inverse","limit":"limit/inverse",
         "fixed2":"two/inverse","fixed4":"four/inverse"}


RINGS = {"ring"+str(count):(64,count) for count in (2,4,8,16,32)}


def pieces(name):
    """Number of transfers and number of pairs contributing to support tension."""
    if name in RINGS:
        return RINGS[name]
    if name not in NAMES:
        raise ValueError(name)
    if name=="limit":
        return 0,0
    n = int(name[5:] if not name.startswith("once") else name[4:])
    return n, (1 if name.startswith("once") else n if name.startswith("every") else 0)


def tension(name,u):
    n,k = pieces(name)
    return (1-(u/(2*n))**2)**k if n else 1.


def field(name,u):
    """f, h, minus the log clock derivative A, and the log ruler derivative B."""
    n,k = pieces(name)
    if not (-2 < u < 2):
        raise ValueError("outside the common regular domain")
    if n==0:
        return math.exp(-u),math.exp(u),1.,1.
    x = u/(2*n)
    f = math.exp(-2*n*math.atanh(x))
    a = 1/(1-x*x)
    return f,(1-x*x)**k/f,a,a*(1-k*x/n)


def critical(name):
    def slope(u):
        _,_,a,b = field(name,u)
        return u*(a+b)-1
    u = brentq(slope,0.,1.5,xtol=5e-15)
    f,h,_,_ = field(name,u)
    return u,h/(u*f)


def direct_error(name):
    """Second evaluation using products of counts and a derivative-free minimum."""
    n,k = pieces(name)
    with localcontext() as ctx:
        ctx.prec = 55
        def impact(u):
            if not n:
                return (2*u).exp()/u
            lo,hi = 1-u/(2*n),1+u/(2*n)
            return hi**(2*n+k)/lo**(2*n-k)/u
        left,right = D(0),D(1)
        for _ in range(110):
            a,b = (2*left+right)/3,(left+2*right)/3
            if impact(a)<impact(b):
                right=b
            else:
                left=a
        return abs(float(impact((left+right)/2))-critical(name)[1])
