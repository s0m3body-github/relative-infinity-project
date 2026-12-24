"""Fixed-quarter optical fits with matched spin inertia and interval checks."""

from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import minimize
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import profile as p
from . import limit as lim
from .limit import I, K1, K2, r, c, m

HERE = Path(__file__).parent
GRID = {**p.GRID, "goal":["shared","all","materials","prompt","delayed"]}
SOURCE = dict(limit=lim.SOURCES, profile=p.SOURCES,
              inputs={k:sha(HERE/k) for k in ("survey.py","survey.md","test_survey.py","limit.json")})
FREQUENCY = ("2.08","0.298","0.186","0.125","0.0900","0.0821","0.0715")
OVERLAP = ("0.428","0.00127","0.00260","0.0000325","0.0000891","0.000424","0.0000691")
PERIODS = 2*np.pi / np.array(FREQUENCY, dtype=float)
WEIGHTS = 4*np.pi*np.array(OVERLAP,dtype=float)**2/(15*0.18)
MODES = [tuple(np.asarray(v) for v in r.c.orbits.load(name)[1:3])
         for name in ("577","secondary")]
W = 2*np.pi / r.P
SCALE = (r.EC.T_SUN / W**2)**(1/3)/r.EC.R_SUN_SECONDS


def oscillator(angle, periods, weights):
    return weights @ np.exp(-1j*angle*periods)


def quantities(state):
    x,y,a,h,i = state
    total = x+y
    axis = SCALE*total**(1/3)
    A, B = 3*total*a*a/(y*axis**2), 3*total*h*h/(x*axis**2)
    u, v = 2*np.sqrt(total*np.array([(a/axis)**3/x, (h/axis)**3/y]))
    base = 0.75 + 0.25*y/total * oscillator(u,*MODES[0])
    beta = 0.25*x/total
    carbon = abs(base + beta*oscillator(v, PERIODS, WEIGHTS)) - beta*(1-WEIGHTS.sum())
    power = abs(base + beta*oscillator(v,*MODES[1]))**2
    G = 1.e12*192*np.pi/5*(W*r.EC.T_SUN)**(5/3)*x*y/total**(1/3)
    return dict(G=float(G), power=float(power), carbon=float(carbon**2),
                feedback=float(K1*A+K2*B), upper=float(0.07*A+0.205*B))


def unrestricted(state):
    # Free photometry can reach the 500 km/s boundary with m1+m2 > 1.
    # Use the arbitrary-size integer cube root already used for the box.
    x,y,a,h,i = (I(F(float(z))) for z in state)
    root = lim.s.cbrt(x+y)
    vel = c.SPEED*root*(y/(x+y))*r.cos_bound((90-i)*r.PI/180)
    return dict(m1=x,m2=y,r1=a,r2=h,inclination=i,
                reference=-c.A0*x*y/root,k1=vel)


def exact(state):
    row = (unrestricted(state) if state[0]+state[1] >= 1
           else r.enclose(state, 0, F(0)))
    x,y,a,h = [row[k] for k in ("m1","m2","r1","r2")]
    A,B = lim.feedback(x,y,a,h)
    u,v = [2*c.OSTAR*((R*R*R*c.RS**3)/(c.SOLAR*M)).sqrt()
           for M,R in ((x,a),(y,h))]
    first = c.e.phasors(u, "577")
    second = c.e.phasors(v, "secondary")
    re,im,total = I(0),I(0),I(0)
    for freq,q in zip(FREQUENCY,OVERLAP,strict=True):
        w = 4*r.PI*F(q)**2/(15*F("0.18"))
        cosine,sine = m.phasor(v*2*r.PI/F(freq))
        re += w*cosine
        im -= w*sine
        total += w
    if not (0 < total.low and total.high * 18 < 16):
        raise ArithmeticError("carbon weights")
    alpha = y/(4*(x+y))
    beta = x/(4*(x+y))
    def square(z):
        re = F(3,4)+alpha*first[0]+beta*z[0]
        im = alpha*first[1]+beta*z[1]
        return re*re+im*im
    amp = square((re, im)).sqrt()
    tail = beta*(1-total)
    lower = amp-tail
    power = square(second)
    if lower.low <= 0 or (amp+tail).high >= 1 or power.high >= 1:
        raise ArithmeticError("power ordering")
    return dict(G=-row["reference"], power=power, carbon=lower*lower,
                feedback=F(K1)*A+F(K2)*B, upper=F("0.07")*A+F("0.205")*B),row


def gate(goal, values):
    G,Q,f = [values[k] for k in ("G","power","feedback")]
    interval = isinstance(G, I)
    L,H,C = (I(F(t)) if interval else t for t in (p.L,p.H,p.C))
    if goal == "shared":
        return [Q*H-L, H-G, G*Q/(1-f)-L]
    if goal == "all":
        return [G*Q-L, H-G/(1-f)]
    if goal == "materials":
        return [G*Q-L, G*values["carbon"]-L, H-G/(1-values["upper"])]
    if goal == "prompt":
        return [C-G, G/(1-f)-C]
    if goal == "delayed":
        return [C-G*Q,G*Q/(1-f)-C]
    raise ValueError(goal)


def readout(state, goal):
    values,row = exact(state)
    direct = quantities(state)
    for k, v in values.items():
        if not float(v.low)-2e-10 <= direct[k] <= float(v.high)+2e-10:
            raise ArithmeticError(("physical point",k))
    optical = []
    for ranges in (r.BOX, r.c.BROAD):
        for (mid,sd), k in zip(ranges,("m1","m2","r1","r2","inclination")):
            optical.extend([row[k]-F(str(mid))+2*F(str(sd)),
                            F(str(mid))+2*F(str(sd))-row[k]])
    for a,b in (("606.9","626.9"),("588.8","644.4")):
        optical.extend([row["k1"]-F(a),F(b)-row["k1"]])
    ok = c.e.sign(optical)
    margins = {name:gate(name,values) for name in GRID["goal"]}
    decisions = {name:c.e.sign(v) for name,v in margins.items()}
    G,Q,f = (direct[k] for k in ("G","power","feedback"))
    lo = max(0.,(1-G*Q/p.L)/f)
    hi = min(1.,(1-G/p.H)/f)
    tracks = {"zero":0., "full":1.}
    if decisions[goal]:
        if goal in ("prompt","delayed"):
            tracks["chosen"] = (1-G*(Q if goal=="delayed" else 1)/p.C)/f
        else:
            tracks["chosen"] = (lo+hi)/2
    records = {}
    for tag,spin in tracks.items():
        if not 0 <= spin <= 1:
            raise ArithmeticError("spin-up")
        prompt = -G/(1-f*spin)
        readings = dict(prompt=prompt,delayed=prompt*Q)
        if tag == "chosen" and goal in ("prompt","delayed") and abs(readings[goal]+p.C)>1.e-10:
            raise ArithmeticError("inverse")
        for law,rate in readings.items():
            times = r.clocks(rate)
            if times["eleven"]["joint_square"] <= times["eleven"]["threshold"]:
                raise ArithmeticError("journal control")
            records[tag+"/"+law] = dict(rate=rate, residual=rate+p.C, spin=spin,
                                        survey=-p.H<=rate<=-p.L, arrivals=times)
    if decisions["materials"]:
        for label,rate in (("slowest",-G*min(Q,direct["carbon"])),
                           ("fastest",-G/(1-direct["upper"]))):
            records["materials/"+label] = dict(rate=rate,residual=rate+p.C,
                                                survey=-p.H<=rate<=-p.L,arrivals=r.clocks(rate))
    return dict(state=state, optical=ok, gates=decisions, signed=records, values=direct,
                common=[lo,hi] if lo<=hi else None, k1=float(row["k1"].low),
                k2=float(row["k1"].low)*state[0]/state[1],
                margins96={k:[a.a for a in v] for k,v in margins.items()},
                optical96=[v.a for v in optical])


def search(setting, radius, shape, goal, initial):
    g = p.model()
    data,best = p.calibration(g,setting,radius,shape)
    params = p.fits.variant(setting,shape)
    base,scale = np.r_[g.START,331.1],np.r_[g.SCALE,30.]
    bounds = list(zip((np.r_[g.LO,220.]-base)/scale,(np.r_[g.HI,500.]-base)/scale))
    optical = np.r_[best["theta"],best["k2"]]
    mean,width = np.array(r.BOX).T

    def state(z):
        return r.b.geometry(z[9],z[10],*z[:3])

    def residual(z):
        return np.r_[data.evaluate(z[:10],z[10],params)[0],
                     (z[9]-data.rv_centre)/data.rv_sd]

    def cost(x):
        d = residual(base+scale*x)
        return float(d@d)

    def constraints(x):
        z = base+scale*x
        point = state(z)
        v = (np.array(point)-mean)/(2*width)
        return np.r_[1-v,1+v,(626.9-z[9])/10,(z[9]-606.9)/10,
                     gate(goal,quantities(point))] - 5.e-6

    first = (optical-base)/scale
    chi = cost(first)
    if abs(chi-best["chi2"]) > 1.e-5:
        raise ArithmeticError("baseline changed")
    z = optical.copy()
    if initial == "interval":
        entry = p.BOUND["winner"]["pair"][1]
        k1,k2 = entry["k1"],entry["k2"]
        _,_,a,h,inc = entry["state"]
        axis = r.b.geometry(k1,k2,1.,1.,inc)[2]
        z[:3] = a/axis,h/axis,inc
        z[9:] = k1,k2
    start = np.clip((z-base)/scale,*np.asarray(bounds).T)
    candidates = []
    def record(x):
        if min(constraints(x)) >= -1.e-6:
            candidates.append((cost(x), x.tolist()))
    record(start)
    opt = minimize(cost,start,method="SLSQP",bounds=bounds,
                   constraints={"type":"ineq","fun":constraints},callback=record,
                   options=dict(maxiter=120,ftol=1.e-7,eps=1.e-5))
    record(opt.x)
    result = dict(converged=bool(opt.success), message=str(opt.message), iterations=int(opt.nit),
                  n=int(data.use.sum()), baseline=chi, example=None,
                  free=readout(state(optical),goal))
    if candidates:
        value,x = min(candidates)
        z = base+scale*np.array(x)
        row = readout(state(z),goal)
        if not row["optical"] or not row["gates"][goal]:
            raise ArithmeticError(("failed independent gate",row["gates"],row["optical"]))
        result["example"] = dict(**row, theta_k2=z.tolist(), optical_chi2=value, delta=value-chi,
                                 signed_sigma=residual(z).tolist())
    return result


def controls():
    tests = [__package__+".test_survey", __package__+".test_limit",
             "simulator.test_eclipse_shape","simulator.test_stellar_overlap",
             "simulator.test_binary_structure","simulator.test_j0651_quadrature",
             "simulator.test_binary_impedance","simulator.test_binary_delay",
             "simulator.test_j0651_secondary","simulator.test_j0651_scale"]
    log = io.StringIO()
    outcome = unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromNames(tests))
    if not outcome.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    checks = [r.original(prep) for prep in r.PREPS]
    differences = r.compare_preparations(*checks)
    return dict(tests=outcome.testsRun, original=checks[0], differences=differences)


def summary(joined=None):
    rows,ids = (collect("j0651-inertia-fit-trial",GRID,lambda q:q["sources"]==SOURCE)
                if joined is None else joined)
    groups,failed,missing = {},[],[]
    for key,packet in rows.items():
        row = packet["row"]
        name = "/".join(map(str,key[:3]))
        goal,initial = key[3:]
        if not row["converged"]:
            failed.append("/".join(map(str,key)))
        target = groups.setdefault(name,dict(baseline=row["baseline"],n=row["n"],fits={}))
        if target["n"] != row["n"] or abs(target["baseline"]-row["baseline"])>1.e-5:
            raise ArithmeticError("changed optical calibration")
        rec = row["example"]
        if not rec:
            missing.append("/".join(map(str,key)))
        def compact(v):
            rates = {k:[q["rate"],q["arrivals"]["eight"]["joint_square"],
                        q["arrivals"]["eleven"]["joint_square"]] for k,q in v["signed"].items()}
            return dict(state=v["state"],k1=v["k1"],k2=v["k2"], optical=v["optical"],
                        gates=v["gates"], common=v["common"], rates=rates)
        if "free" not in target:
            target["free"] = compact(row["free"])
            target["free"]["rates"] = {k:v for k,v in target["free"]["rates"].items()
                                       if k.startswith(("zero/","full/"))}
        fit = target["fits"].setdefault(goal,{})
        fit[initial] = None if not rec else dict(delta=rec["delta"],converged=row["converged"],
                                                  **compact(rec))
    for group in groups.values():
        group["best"] = {}
        for goal,pair in group["fits"].items():
            valid = [(q["delta"],k) for k,q in pair.items() if q]
            group["best"][goal] = min(valid) if valid else None
    return dict(inputs=ids,sources=SOURCE,failed=sorted(failed),missing=sorted(missing),groups=groups)


if __name__ == "__main__":
    action,*args = sys.argv[1:]
    if action == "trial":
        par = dict(zip(GRID,args,strict=True))
        par["radius"] = int(par["radius"])
        evidence("reading",dict(parameters=par,sources=SOURCE,row=search(**par)))
    elif action == "controls":
        evidence("summary",controls())
    elif action == "score":
        evidence("summary",summary())
    else:
        raise ValueError(action)
    verdict("diagnostic")
