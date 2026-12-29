"""Distribution-free entropy bracket under a specified physical renewal law."""
from fractions import Fraction as F
from .drift import specimen,GRID

HALF = F(1,2)


def diagnostic(name,rho):
    weights = specimen(name)
    # Row-vector propagation, with a forced independent reset on a separate arm.
    after = [p*w for p,w in zip(GRID,weights)]
    out = [2*sum(after)*(1-sum(after))]
    for _ in range(2):
        total = sum(after)
        after = [rho*x+(1-rho)*v*total for x,v in zip(after,weights)]
        out.append(2*sum(x*(1-p) for x,p in zip(after,GRID)))
    return tuple(out)


def enclose(obs,e,rho=None):
    """Interval extension for the mismatch probability on two held reads."""
    baseline,a,b = obs
    lo = max(0,baseline-e)
    hi = min(HALF,baseline+e)
    if rho is not None:
        if not rho:
            return 0,hi
        return max(0,(a-e-(1-rho)*hi)/rho),min(hi,(a+e-(1-rho)*lo)/rho)
    x,y = baseline-a,baseline-b
    vmin = max(0,x-2*e)**2/(y+2*e) if y+2*e>0 else 0
    vmax = (x+2*e)**2/(y-2*e) if y>2*e else hi
    return max(0,lo-vmax),min(hi,hi-vmin)


def passes(rho,j,calibrated):
    # Simultaneously cover both the sampling deviation and the reported radius.
    radius = F(2,2**j)
    def interval(name):
        return enclose(diagnostic(name,rho),radius,rho if calibrated else None)
    a,b = interval("stored"),interval("channel")
    return (2*b[0])**2>2*a[1]


def price(rho):
    flags = []
    for name in ("stored","coin","channel","rich","A","B"):
        truth = diagnostic(name,F(1))[1]
        vals = diagnostic(name,rho)
        for j in range(1,61):
            for given in (rho,None):
                a,b = enclose(vals,F(1,2**j),given)
                if not 0<=a<=truth<=b<=HALF:
                    flags.append("coverage")
    def sufficient(known):
        for j in range(1,61):
            if passes(rho,j,known):
                return dict(j=j,groups_per_arm=3*4**j)
        return None
    blind,known = sufficient(False),sufficient(True)
    if bool(blind)!=bool(rho) or bool(known)!=bool(rho):
        flags.append("range")
    return dict(flags=flags,retention=str(rho),blind=blind,calibrated=known)
