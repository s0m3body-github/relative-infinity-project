"""An explicit local implementation and the effect of a persistent gate on first passage."""
from math import comb, exp, fsum, log, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.optimize import brentq

from . import laws

DEGREES = {"two":2,"four":4,"six":6,"twelve":12}
# Retention of independent link state and independent private state respectively.
MEMORY = {"fresh":(0.,0.),"links":(.5,0.),"slowlinks":(.9,0.),
          "private":(0.,.5),"both":(.5,.5)}
SUN = (Path(__file__).resolve().parents[4]/
       "foundations/local_dynamics/contact_clock/results/measurements.json")


def domain(name,z):
    u,_ = laws.critical(name)
    n,k = laws.pieces(name)
    def margin(v):
        return z*log(laws.tension(name,v))-log(laws.field(name,v)[0])
    # Derivative A(1-z*k*u/(2*n*n)). Search only the decreasing side.
    peak = 2*n*n/(z*k) if k else 2.
    high = 1.999999
    cutoff = brentq(margin,peak,high) if peak<high and margin(high)<0 else None
    f,h,*_ = laws.field(name,u)
    correlation = (f/h-f*f)/(f*(1-f))
    return dict(ray=u,through_ray=margin(u)>=0,log_margin_ray=margin(u),
                cutoff_below_1999999= cutoff,required_correlation=correlation,
                covariance_allows_ray=z*correlation<=1+1e-12)


def rates(name,z,u):
    f,h,*_ = laws.field(name,u)
    p = laws.tension(name,u)
    private = f/p**z
    if not 0<private<=1:
        raise ValueError("the required private availability is impossible")
    speed = private**2*p**(2*z-1)
    if abs(speed-f/h)>3e-13:
        raise ArithmeticError("stationary signal rate")
    return dict(clock=f,clear=p,private=private,speed=speed)


def renewal(z,r,mode):
    """Mean steps from arrival through one new link, unvisited target side."""
    edge,site = MEMORY[mode]
    p,a = r["clear"],r["private"]
    if mode=="fresh":
        return 1/r["speed"]
    def excess(t):
        g = p+(1-p)*edge**t
        b = a+(1-a)*site**t
        return g**z*b*(g**(z-1)*b-p**(z-1)*a)
    terms = 512 if edge>.5 else 80
    return (1+fsum(excess(t) for t in range(1,terms+1)))/r["speed"]


def binomial(m,p):
    return [comb(m,i)*p**i*(1-p)**(m-i) for i in range(m+1)]


def transition(m,p,keep):
    return np.array([np.convolve(binomial(i,keep+(1-keep)*p),binomial(m-i,(1-keep)*p))
                     for i in range(m+1)])


def matrix(z,r,mode):
    """Independent finite Markov calculation. Last state is the open pair."""
    edge,site = MEMORY[mode]
    p,a = r["clear"],r["private"]
    step = np.kron(transition(2*z-1,p,edge),transition(2,a,site))
    rows = len(step)-1
    later = np.linalg.solve(np.eye(rows)-step[:-1,:-1],np.ones(rows))
    waiting = 1+step[:,:-1]@later
    # At t=0 all z source links and one private gate were just open.
    incoming = np.kron([0.]*z+binomial(z-1,p),[0.,1-a,a])
    return float(incoming@waiting),float(waiting[-1])


def weak(name,z,mode):
    def slope(u):
        return (renewal(z,rates(name,z,u),mode)-1)/u
    small = slope(5.e-5)
    large = slope(1.e-4)
    _,site = MEMORY[mode]
    linear = 2+site/(1-site)
    rows = []
    for row in json.loads(SUN.read_text())["eclipses"]:
        prediction = row["prediction"]*linear/2
        diff = prediction-row["observed"]
        rows.append(dict(setting=row["setting"],estimate=prediction,
                         observed=row["observed"],error=row["observed_se"],
                         residual=diff,within_two=abs(diff)<=2*row["observed_se"],
                         reference_residual=row["residual"]))
    return dict(slope=linear,numerical=[large,small],error=abs(2*small-large-linear),eclipses=rows)


def sample(z,r,mode,seed,back=False,size=262144):
    """Simulate independent first passages, each starting just after arrival."""
    rng = np.random.default_rng(seed)
    edge,site = MEMORY[mode]
    p,a = r["clear"],r["private"]
    links = (np.full(size,2*z-1) if back else z+rng.binomial(z-1,p,size))
    sites = (np.full(size,2) if back else 1+rng.binomial(1,a,size))
    total = squared = 0
    for t in range(1,20001):
        # Conditional on an open predecessor a bit closes with (1-keep)*(1-p).
        links = (links-rng.binomial(links,(1-edge)*(1-p))
                 +rng.binomial(2*z-1-links,(1-edge)*p))
        sites = (sites-rng.binomial(sites,(1-site)*(1-a))
                 +rng.binomial(2-sites,(1-site)*a))
        left = (links!=2*z-1)|(sites!=2)
        count = size if t==1 else remaining
        remaining = int(left.sum())
        total += (count-remaining)*t
        squared += (count-remaining)*t*t
        if not remaining:
            mean = total/size
            return dict(mean=mean,se=sqrt(max(0.,squared/size-mean**2)/(size-1)),
                        count=size,maximum=t,seed=seed)
        links,sites = links[left],sites[left]
    raise ArithmeticError("unresolved waiting-time tail")


def run(name,degree,mode):
    z = DEGREES[degree]
    scope = domain(name,z)
    weak_field = weak(name,z,mode)
    points = {}
    for key,u in (("weak",.025),("middle",.25),("ray",scope["ray"]),("inside",.75)):
        try:
            r = rates(name,z,u)
        except ValueError:
            points[key] = dict(u=u,available=False)
            continue
        direct,back = matrix(z,r,mode)
        mean = renewal(z,r,mode)
        if abs(direct-mean)>2e-10 or abs(back-1/r["speed"])>2e-10:
            raise ArithmeticError((name,degree,mode,key,"first-passage disagreement"))
        points[key] = dict(u=u,available=True,rates=r,steps=direct,back=back,
                           forward_minus_back=direct-back,local_speed_ratio=back/direct,
                           renewal_error=abs(direct-mean))
    which = "ray" if scope["through_ray"] else "middle"
    if not points[which]["available"]:
        which = "weak"
    chosen = points[which]
    seed = 120000+1000*laws.NAMES.index(name)+z*20+2*list(MEMORY).index(mode)
    trials = {}
    for j,key in enumerate(("steps","back")):
        row = sample(z,chosen["rates"],mode,seed+j,back=bool(j))
        row["z_score"] = (row["mean"]-chosen[key])/row["se"]
        trials[key] = row
    return dict(law=name,degree=degree,mode=mode,scope=scope,points=points,
                weak=weak_field,sampled_at=which,trials=trials)
