"""Frozen finite-load timings. Separate proper-time solution with algebraic recoil."""
from math import asinh, cos, cosh, exp, hypot, log, pi, sin, sinh, sqrt, tanh
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from ..reflector.batch import run
from . import loaded

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("loaded.py","loaded-forecast.md","protocol.md","shift-push.json",
                                 "observer-loaded.json","passive.py")]+["simulator/physical_memory.py"]
CASES = {f"{g}-m{j}-{name}":(g,j/1000.,name) for g in (256,64) for j in (1,5,10,20)
         for name in ("one","half","full","earlier","cycle")}
CONTROL = {f"proper-{g}-{name}":(g,.01,name) for g in (256,64) for name in ("one","half","earlier")}


def delay(m,name):
    return dict(one=None,half=192.,full=384.,earlier=192*sqrt(1-m),cycle=384*sqrt(1-m))[name]


def proper(g,m,d):
    """Evolve bead momentum in the lab, face momentum by subtraction.

    State includes the incident null coordinate's design parameter. Rebuild
    the launch analytically. No use of the RK4 velocity or drive functions.
    """
    w = pi/192
    lam = sqrt(2*g)
    starts = [0.,0. if d is None else d]

    def beam(u):
        angle,drive = 0.,0.
        for start in starts:
            x = min(48.,max(0.,u-start))
            t = pi*x/24
            # acceleration of each lobe = log(1.02) sin^4(pi x /48) / 36
            angle += log(1.02)*(3*t-4*sin(t)+sin(2*t)/2)/(12*pi)
            if 0.<x<48.:
                drive += log(1.02)*(1-cos(t))**2/144
        return exp(angle),sqrt(.5*drive)*complex(cos(u),-sin(u))

    def rhs(t,state):
        u,qr,qi,pr,pim,x,j,k,r,waste = state
        q,p = complex(qr,qi),complex(pr,pim)
        mf = 1-m+.5*(abs(q)**2+abs(p)**2+m*(w*x)**2)
        eta = asinh((k+r-waste-m*j)/mf)
        xi = asinh(j)
        h = exp(eta)
        design,a0 = beam(u)
        a,c = design*a0/h,lam*p/2
        acceleration = -q-lam*(a+c)
        return (design/h,pr,pim,acceleration.real,acceleration.imag,tanh(xi-eta),
                -w*w*x*cosh(xi)/cosh(xi-eta),h*abs(a)**2,abs(c)**2/h,h*abs(a+c)**2)

    sol = solve_ivp(rhs,(0.,1152.),np.zeros(10),method="LSODA",rtol=1.e-11,atol=2.e-14,
                    max_step=.75,t_eval=[768.,1152.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    result = {}
    for key,s in zip(("first","final"),sol.y.T):
        u,qr,qi,pr,pim,x,j,k,r,waste = map(float,s)
        mf = 1-m+.5*(qr*qr+qi*qi+pr*pr+pim*pim+m*(w*x)**2)
        face_p = k+r-waste-m*j
        eta = asinh(face_p/mf)
        xi = asinh(j)
        result[key] = dict(mechanical=[tanh(xi-eta),w*x],returned=r,transmitted=waste,
                           incident=k,energy_error=(hypot(mf,face_p)+m*hypot(1.,j)-1+r+waste-k)/.01,
                           proper_parameter=u)
    return dict(**result,evaluations=sol.nfev)


def evaluate(part):
    if part in CONTROL:
        g,m,name = CONTROL[part]
        result = proper(g,m,delay(m,name))
        errors = [abs(result[s]["energy_error"]) for s in ("first","final")]
        return dict(data=result,flags=[] if max(errors)<1.e-5 else ["energy"])
    g,m,name = CASES[part]
    d = delay(m,name)
    field = [(0.,2.,1.)] if d is None else [(0.,1.,1.),(d,1.,1.)]
    a,b = [loaded.solve(g,m,0.,field,n*g) for n in (8,16)]
    errors = dict(energy=max(q["energy_error"] for q in (a,b)),
        momentum=max(q["momentum_error"] for q in (a,b)),
        absolute=max(abs(q[t]["incident"]/.01-1) for t in ("first","final") for q in (a,b)),
        identity=max(abs(q[t]["identity_error"]) for t in ("first","final") for q in (a,b)),
        cost=max(-q[t]["slack"] for t in ("first","final") for q in (a,b)),
        state=max(loaded.distance(a[t]["mechanical"],b[t]["mechanical"])/loaded.ETA for t in ("first","final")),
        lab=max(abs(a[t][k]-b[t][k])/.01 for t in ("first","final")
                for k in ("incident","returned","transmitted","delta")))
    return dict(g=g,m=m,delay=d,coarse=a,fine=b,errors=errors,
                flags=[k for k,x in errors.items() if not x<(1.e-4 if k=="state" else 1.e-5)])


def review(rows):
    results,flags = {},[]
    for g in (64,256):
        for j in (1,5,10,20):
            prefix = f"{g}-m{j}"
            def last(k):
                return rows[prefix+"-"+k]["fine"]["final"]
            base = last("one")
            table = dict(predicted_old_ratio=cos(pi/(2*sqrt(1-j/1000)))**2)
            for name in ("half","earlier","full","cycle"):
                row = last(name)
                table[name] = dict(ratio=row["mechanical_per_mass"]/base["mechanical_per_mass"],
                       state_gap=loaded.distance(row["mechanical"],base["mechanical"]))
            if j==10 and (table["half"]["ratio"]<100*table["earlier"]["ratio"]
                          or table["full"]["state_gap"]<=table["cycle"]["state_gap"]):
                flags.append(prefix+" timing")
            results[prefix] = table
    checks = {}
    for key,(g,m,case) in CONTROL.items():
        a = rows[key]["data"]
        b = rows[f"{g}-m10-{case}"]["fine"]
        ds = max(loaded.distance(a[t]["mechanical"],b[t]["mechanical"])/loaded.ETA
                 for t in ("first","final"))
        diff = max(abs(a[t][k]-b[t][k])/.01 for t in ("first","final")
                   for k in ("incident","returned","transmitted"))
        checks[key] = dict(state=ds,lab=diff)
        if ds>=1.e-4 or diff>=1.e-5:
            flags.append(key+" proper-time crosscheck")
    return dict(results=results,checks=checks,flags=flags)


if __name__=="__main__":
    run("observer-shift",(*CASES,*CONTROL),FILES,evaluate,review)
