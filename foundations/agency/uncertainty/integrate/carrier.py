"""Compare two local pointer settings with independent integrated carrier weights."""
from fractions import Fraction as F
from math import ceil, hypot, log, sqrt, log1p, exp
import numpy as np
from quantum.energy_exchange.assembly.memory.transfer.repair.bath import detector as d, pair_study


def score(raw,reverse,epsilon):
    i,j = (0,1) if reverse else (1,0)
    # Pointers in order ++,+-,-+,--. Reorder the first pair before
    # taking its two one-site expectations. S stays in the original axes.
    p = raw["probs"][i]
    rare,other = (p[2],p[1]) if reverse else (p[1],p[2])
    u,v = raw["means"][i],raw["means"][j]
    m = 2*(other-rare)
    return dict(S=raw["total"],u=u,v=v,m=m,rare=rare,
                W=u+hypot(v,m),linear=u+.6*epsilon*v+.8*m)


def cost(v,eta):
    # All four risk statements below use 1% in each direction.
    x = float(v)**2
    z,t = ceil(64*log(100.)/x),ceil(32*log(100.)/x)
    f = (1+sqrt(1-float(eta)**2))/2
    return dict(ZX=z,XZ=t,sufficient=z+t,necessary=ceil(log(.0396)/log(f)),
                click_1e_6=1-exp(z*log1p(-1e-6)),largest_click_for_one_percent=-np.expm1(log(.99)/z))


def exact(key,eta):
    rev = key==18
    sign = -1 if rev else 1
    weights = d.p.integrate(*pair_study.KEYS[key])["hist"]
    # Reconstruct the rational detector expectations before the radicals.
    u = v = m = F(0)
    phase = (1,0,-1,0)
    for code,prob in weights.items():
        i,j,z = map(int,code)
        if rev:
            i,j = j,i
        u += F(prob)*z*phase[j]
        v += F(prob)*z*phase[i]*eta
        m += F(prob)*(1-z)*phase[j]
    fixed = u+F(3,5)*sign*v+F(4,5)*m
    gap = v*v+m*m-(1-u)**2
    rho = d.fade(d.histogram(key),*( (1.,float(eta)) if rev else (float(eta),1.) ))
    read = score(d.measure(rho),rev,sign)
    error = max(abs(float(value)-read[k]) for k,value in zip(("u","v","m","linear"),(u,v,m,fixed)))
    assert m==1-u and gap==v*v
    trial = cost(v,eta) if v else {}
    if fixed>1:
        trial["linear"] = 4*ceil((24/5)**2*log(100)/(2*float(fixed-1)**2))
    if read["S"]>1+1e-10:
        # The decision boundary is halfway from 1 to S. Equal thirds.
        trial["old"] = 3*ceil(2*6**2*log(100)/(3*(read["S"]-1)**2))
    return dict(flags=[] if error<1e-10 else ["pointer"],key=key,eta=str(eta),error=error,
                rational=list(map(str,(u,v,m,fixed,gap))),trial=trial,**read)


def perturb(key,phase,turn):
    row = d.integrate(key,phase,turn)
    sign = -1 if key==18 else 1
    raw = score(row["raw"],key==18,sign)
    calibrated = score(row["calibrated"],key==18,sign)
    wrong = score(row["raw"],key!=18,-sign)
    return dict(**{k:row[k] for k in ("key","phase","turn","rectangles","error","flags",
                "return_all","negativity")},raw=raw,calibrated=calibrated,opposite=wrong)


def all_speeds(k):
    # This additional scan is exploratory. The two chosen labels were
    # specified before the scan. Use both orderings for diagnostics only.
    row = d.p.integrate(*pair_study.KEYS[k])
    rho = sum(float(F(p))*d.p.state(*map(int,key)) for key,p in row["hist"].items())
    read = d.measure(rho)
    options = [score(read,order,1) for order in (False,True)]
    signalled = max(o["W"] for o in options)>1+1e-10
    return dict(flags=["separable"] if signalled and d.p.negativity(rho)<1e-10 else [],
                S=read["total"],W=[o["W"] for o in options],negativity=d.p.negativity(rho))
