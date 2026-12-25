"""Relativistic recoil and a dynamical memory. Pulses are boundary data only."""
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("test_wave.py","wave-protocol.md","wave-push.json","register-protocol.md")]
VARIANTS = ("main","wait","low","high","absent","repeat","opposite","disabled","dark","spin","g16","g64","empty")
PARTS = {v+"-"+label:(v,line) for v in VARIANTS for line,label in enumerate(("plus","minus"))
         if line==0 or v not in ("absent","empty")}
N = .01


def pulse(s,start,duration,freq,energy):
    u = s-start
    if not 0 < u < duration:
        return 0j
    return (sqrt(8*energy/(3*duration))*sin(pi*u/duration)**2
            *complex(cos(freq*u),-sin(freq*u)))


def launch(v,line):
    read = 1344. if v=="wait" else 320.
    start = float(np.random.default_rng(8143).uniform(8,24)) if v in ("low","high") else 16.
    k = .01*{"low":.99,"high":1.01}.get(v,1.)**2
    pulses = [] if v in ("empty","absent") else [(start,48.,1.,k,line)]
    if v in ("repeat","opposite"):
        pulses.append((112.,48.,1.,k,line if v=="repeat" else 1-line))
    if v not in ("empty","dark"):
        pulses.append((read,384.,.51,.001,2))
    return pulses,read


def mass(y,alpha):
    c,j = y[12],y[14]
    b = np.array([1+40*j,1-40*j,1+alpha*c])
    return 1+.5*sum(b[i]*(y[2*i]**2+y[2*i+1]**2+y[6+2*i]**2+y[7+2*i]**2) for i in range(3))


def flow(y,incident,coupling,alpha):
    # Time here is incoming null coordinate. No clock or run label is passed.
    c,s,j,eta = y[12:16]
    h = exp(eta)
    b = (1+40*j,1-40*j,1+alpha*c)
    u = []
    m,force = 1.,0.
    dy = [0.]*27
    for i,f in enumerate(incident):
        a = f/h
        q,p = complex(y[2*i],y[2*i+1]),complex(y[6+2*i],y[7+2*i])
        u.append(.5*(abs(q)**2+abs(p)**2))
        m += b[i]*u[-1]
        d = coupling[i]*b[i]*p/2
        force -= 2*(d.conjugate()*a).real
        dq = h*b[i]*p
        dp = -h*(b[i]*q+coupling[i]*(a+d))
        dy[2*i:2*i+2] = dq.real,dq.imag
        dy[6+2*i:8+2*i] = dp.real,dp.imag
        dy[18+i],dy[21+i],dy[24+i] = abs(f)**2,abs(d)**2,abs(f+h*d)**2
    mu,rho = 40*(u[0]-u[1]),alpha*u[2]
    dy[12:18] = -2*h*mu*s,2*h*(mu*c-rho*j),2*h*rho*s,h*force/m,(h*h-1)/2,h
    return dy


def solve(v,line,tol,step):
    pulses,read = launch(v,line)
    k = sum(p[3] for p in pulses)
    scale = k or 1.
    lam = sqrt(2*{"g16":16.,"g64":64.}.get(v,1.))
    coupling = (lam,lam,sqrt(.3))
    alpha = 0. if v=="disabled" else 50.
    y = np.zeros(27)
    y[14] = .1*N if v=="spin" else 0.
    y[13] = sqrt(N*N-y[14]**2)

    def rhs(s,y):
        f = [0j]*3
        for start,duration,freq,energy,i in pulses:
            f[i] += pulse(s,start,duration,freq,energy)
        return flow(y,f,coupling,alpha)

    cuts = {"quiet":256., "before":read, "after":read+384., "end":read+1024.}
    errors = dict(energy=0.,momentum=0.,norm=0.)
    states = {}
    t = 0.
    for name,end in cuts.items():
        sol = solve_ivp(rhs,(t,end),y,method="LSODA",rtol=tol,atol=tol*1.e-5,max_step=step)
        if not sol.success or not np.isfinite(sol.y).all():
            raise ArithmeticError(sol.message)
        t,y = end,sol.y[:,-1].copy()
        e,p = mass(sol.y,alpha)*np.array([np.cosh(sol.y[15]),np.sinh(sol.y[15])])
        ki,r,w = sol.y[18:].reshape(3,3,-1).sum(axis=1)
        for key,a in (("energy",(e-1-ki+r+w)/scale),("momentum",(p-ki-r+w)/scale),
                      ("norm",np.linalg.norm(sol.y[12:15],axis=0)/N-1)):
            errors[key] = max(errors[key],float(np.max(abs(a))))
        states[name] = dict(s=end,x=y[16],proper=y[17],eta=y[15],energy=e[-1],momentum=p[-1],
                            C=y[12]/N,S=y[13]/N,J=y[14]/N,excitation=mass(y,alpha)-1,
                            oscillators=y[:12].tolist(),incident=y[18:21].tolist(),
                            returned=y[21:24].tolist(),transmitted=y[24:].tolist())
    errors["preparation"] = abs(ki[-1]-k)/scale
    delta = states["end"]["excitation"]
    errors["bound_shortfall"] = max(0.,delta*(1+delta/2)+r[-1]*(1+2*k)-k)/scale
    return dict(pulses=pulses,states=states,errors=errors,
                fraction=y[23]/.001 if v not in ("empty","dark") else None)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_wave")
    v,line = PARTS[part]
    a,b = [solve(v,line,t,h) for t,h in [(1.e-9,.5),(1.e-11,.25)]]
    changes = {key:max(abs(a["states"][n][key]-b["states"][n][key]) for n in b["states"])
               for key in ("C","S","J")}
    changes["fraction"] = abs((a["fraction"] or 0.)-(b["fraction"] or 0.))
    changes["port_returns"] = max(abs(x-y) for x,y in zip(a["states"]["end"]["returned"],
                                                         b["states"]["end"]["returned"]))/0.001
    flags = [k for obj in (a["errors"],b["errors"],changes) for k,x in obj.items() if not x<1.e-5]
    return dict(coarse=a,fine=b,changes=changes,flags=flags)


def review(rows):
    flags,pairs = [],{}
    for v in VARIANTS:
        if v+"-minus" not in rows:
            continue
        a,b = (rows[v+"-"+p]["fine"] for p in ("plus","minus"))
        x,y = (r["states"]["quiet"] for r in (a,b))
        diff = {k:abs(x[k]-y[k]) for k in ("x","eta","proper","energy","momentum")}
        gap = y["C"]-x["C"]
        remnant = max(x["excitation"],y["excitation"])/.01
        first,second = a["fraction"],b["fraction"]
        pairs[v] = dict(mismatch=diff,contrast=gap,residual=remnant,plus=first,minus=second)
        if v in ("main","wait","low","high"):
            if max(diff.values())>=1.e-8 or remnant>=1.e-8 or gap<=1.8:
                flags.append(v+" storage")
            if first<=.8 or second>=.1:
                flags.append(v+" decision")
        if v=="disabled" and abs(first-second)>=1.e-8:
            flags.append("isolation")
    if not (abs(pairs["g64"]["contrast"])<.1 and
            abs(pairs["g64"]["contrast"])<abs(pairs["g16"]["contrast"])<abs(pairs["main"]["contrast"])):
        flags.append("gain")
    return dict(pairs=pairs,flags=flags,
                max_errors={key:max(rows[p][r]["errors"][key] for p in PARTS for r in ("coarse","fine"))
                            for key in rows["main-plus"]["fine"]["errors"]},
                max_changes={key:max(rows[p]["changes"][key] for p in PARTS)
                             for key in rows["main-plus"]["changes"]})


if __name__=="__main__":
    run("observer-wave",(*PARTS,"tests"),FILES,evaluate,review)
