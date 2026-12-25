"""Transfer one spatial stencil to real emission and a light-front overlap diagnostic."""
from functools import lru_cache
from math import asinh, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from . import flight as f
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = f.FILES+[HERE/n for n in ("flight.py","emitter-flight.json","test_current.py",
                                  "current-protocol.md","current-push.json")]
WEIGHTS = (0.,1/6,1/3)
PITCH = (1., f.BOHR/4, f.BOHR/2, f.BOHR)
PARTS = ["tests","beam","continuum"]+[
    f"loop-{j}-{i}" for j in range(3) for i in range(10)]+[
    f"transfer-{j}-{i}-{p}" for j in range(3) for i in (0,4,9) for p in (1,2,3)]+[
    f"real-{z}-{a}-{i}" for z in (1,2) for a in range(4) for i in range(3)]


def symbol(k,h,c):
    """Staggered momentum, link interpolation, periodic current and derivative."""
    u = k*(.5*h)
    s = np.sin(u)
    K = 2*s*(1+c*s*s)/h
    C = np.cos(u)*(1+3*c*s*s)
    dd = .5*h*s*(6*c-1-9*c*s*s)
    return K,C,K*C,C*C+K*dd


@lru_cache(None)
def nodes(n):
    x,w = roots_legendre(n)
    return .5*(x+1),.5*w


def polar(x,h,c,n):
    # Square zone split into octants. Average the two differentiated axes.
    u,w = nodes(n)
    angle = pi*u/4
    ax,ay = np.cos(angle),np.sin(angle)
    a = 1-x
    span = np.arcsinh(pi/(h*a*ax))
    v = span[:,None]*u
    r = a*np.sinh(v)
    area = r*a*np.cosh(v)*span[:,None]
    p,_,_,dx = symbol(r*ax[:,None],h,c)
    q,_,_,dy = symbol(r*ay[:,None],h,c)
    denom = a*a+p*p+q*q
    return float(a*a*np.sum(w[:,None]*w*area*(dx+dy)/denom**2))


def quadrant(a,h,n):
    u,w = nodes(n)
    span = asinh(pi/(h*a))
    k = a*np.sinh(u*span)
    return k, w*a*span*np.cosh(u*span)


def cartesian(x,h,c,n):
    # Independent rectangular integration of the positive bulk term.
    a = 1-x
    k,w = quadrant(a,h,n)
    p,_,d,_ = symbol(k,h,c)
    denom = a*a+p[:,None]**2+p**2
    return float((16*a*a/pi)*np.sum((w*d*d)[:,None]*w/denom**3))


def shifted(x,h,c,n,q):
    # Spin-flip overlap at finite +q along the first axis. Sum the two k_x signs.
    a = 1-x
    k,w = quadrant(a,h,n)
    p,_,d,_ = symbol(k,h,c)
    denom = a*a+p[None,:]**2+p[:,None]**2

    def line(impulse):
        total = 0.
        for sign in (-1,1):
            t,_,v,_ = symbol(sign*k+impulse,h,c)
            diff = (v-sign*d)/q
            total += np.sum((w*diff)[:,None]*w/(denom*(a*a+t[:,None]**2+p**2)))
        return float((2*x*a/pi)*total)
    charge = line(a*q)
    return [charge,x*charge,a*line(-x*q)]


def loop(h,c):
    levels = []
    for n in (24,48,96,144):
        t,b = nodes(n)
        x = 1-t*t
        scale = 2*t*b
        values = []
        for integral in (polar,cartesian):
            v = np.array([integral(xi,h,c,n) for xi in x])
            values.append([float(scale@(x*v)),float(scale@(x*x*v))])
        gap = float(np.max(abs(np.subtract(*values))))
        levels.append(dict(n=n,direct=values[0],parts=values[1],gap=gap))
    d = levels[-1]
    shift = float(np.max(abs(np.subtract(d["direct"],levels[-2]["direct"]))))
    return dict(levels=levels,c=c,h=h,change=shift,coefficient=d["direct"][0],
                fermion=d["direct"][1],flags=[] if max(d["gap"],shift)<2.e-10 else ["integration"])


def transfer(x,h,c):
    base = polar(x,h,c,144)
    target = np.array([x,x*x,-x*x])*base
    rows = []
    for q in (.01,.001,.0001):
        v = shifted(x,h,c,144,q)
        rows.append(dict(q=q,values=v,error=float(max(abs(v-target))),total=v[1]+v[2]))
    return dict(x=x,h=h,c=c,limit=target.tolist(),rows=rows,
                flags=[] if rows[-1]["error"]<1.e-6 and abs(rows[-1]["total"])<1.e-6 else ["forward"])


def continuum():
    # r/a = tan(theta), 2*r*dr*a^2/(r^2+a^2)^2 = sin(2 theta) dtheta.
    x,w = nodes(64)
    angle = pi*x/2
    radial = w@np.sin(2*angle)*pi/2
    vals = [float(w@power*radial) for power in (x,x*x,-x*x)]
    return dict(values=vals,alpha=f.ALPHA,leading=f.ALPHA/pi*vals[0],
                flags=[] if max(abs(np.subtract(vals,[.5,1/3,-1/3])))<1.e-12 else ["continuum"])


def radiation(z,speed,axis,h,c,n):
    # Direct radial k integration. Use the same derivative as in the virtual test.
    x,gap,_ = f.atom(z)
    gamma = 1/sqrt(1-speed**2)
    b = np.array(f.AXES[axis])*speed/np.linalg.norm(f.AXES[axis])
    m,wt = f.sphere(n,True)
    p = m@b
    u = (1-x/2)/(gamma*(1-p))
    for j in range(5):
        K,C,_,_ = symbol(m*u[:,None],h*gap,c)
        y = np.sqrt(f.dot(K,K))
        direction = K/y[:,None]
        diff = y-p*u+x/(2*gamma)*(u*u-y*y)-(1-x/2)/gamma
        slope = (1-x*y/gamma)*f.dot(direction,m*C)+x*u/gamma-p
        if j<4:
            u -= diff/slope
    if max(abs(diff))>1.e-11 or min(slope)<=0:
        raise ArithmeticError("shell")
    coupling = .5*f.dot(1-direction**2,C*C)
    return float((1-x)*np.sum(wt*coupling*u*u*y*(1-direction@b)**2/slope))


def real(z,a,i):
    v = f.SPEEDS[i]
    rows = []
    for h in PITCH:
        values = [[radiation(z,v,a,h,c,n) for c in WEIGHTS] for n in (32,72)]
        reference = f.integrate(z,v,a,h,72,"K")
        gap = abs(values[-1][0]-reference["moving"])
        rows.append(dict(h=h,rates=values,agreement=gap,slope=reference["slope"],t=reference["t"]))
    return dict(z=z,axis=a,speed=v,rows=rows,
                flags=[] if max(r["agreement"] for r in rows)<2.e-10 else ["old"])


def beam():
    data = f.counts()
    tau = f.atom(1)[2]
    groups = {}
    out = []
    for name,row in data.items():
        for key in ("beat","setting"):
            speed = row[key]["speed"]
            if speed not in groups:
                groups[speed] = [radiation(1,speed/float(f.beam.C_CM_NS),0,1.,c,48) for c in WEIGHTS]
            pred = [-row["delta_cm"]*rate/(speed*tau) for rate in groups[speed]]
            pred.extend(row[key][channel]["log"] for channel in ("electric","reference"))
            out.append(dict(scan=name,kind=key,signed=[p-log(row["observed"]) for p in pred],
                            ok=[log(row["low"])<=p<=log(row["high"]) for p in pred]))
    return dict(rows=out,flags=[r["scan"] for r in out if len(set(r["ok"][:3]))>1])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_current")
    if part=="continuum":
        return continuum()
    if part=="beam":
        return beam()
    kind,*args = part.split("-")
    indices = list(map(int,args))
    if kind=="real":
        return real(*indices)
    j,i = indices[:2]
    if kind=="loop":
        return loop(2.**(-i),WEIGHTS[j])
    return transfer(indices[2]/4,2.**(-i),WEIGHTS[j])


def review(rows):
    slopes = []
    flags = []
    for j,c in enumerate(WEIGHTS):
        seq = [rows[f"loop-{j}-{i}"] for i in range(10)]
        scaled = [(a["coefficient"]-.5)/a["h"]**2 for a in seq]
        actual = np.diff(scaled)/log(2)
        expected = -(1-6*c)/48
        if abs(actual[-1]-expected)>=.001:
            flags.append(f"slope-{j}")
        slopes.append(dict(c=c,scaled=scaled,slope=actual.tolist(),expected=expected,
                           coarse=seq[0]["coefficient"],fine=seq[-1]["coefficient"],
                           stress=seq[-1]["fermion"]))
    contrast = []
    for z in (1,2):
        for i in range(3):
            sets = [rows[f"real-{z}-{a}-{i}"] for a in range(4)]
            for j,c in enumerate(WEIGHTS):
                delta,noise = [],[]
                for k in range(len(PITCH)):
                    vals = np.array([s["rows"][k]["rates"] for s in sets])
                    delta.append(float(np.ptp(vals[:,-1,j])))
                    noise.append(float(np.max(abs(np.diff(vals[:,:,j],axis=1)))))
                ratios = [delta[k]/delta[k-1] if min(delta[k-1],delta[k])>max(1.e-13,
                          8*max(noise[k-1],noise[k])) else None for k in (2,3)]
                contrast.append(dict(z=z,b=f.SPEEDS[i],c=c,spread=delta,noise=noise,ratios=ratios))
    loops = [z for k,z in rows.items() if k.startswith("loop-")]
    finite = [z for k,z in rows.items() if k.startswith("transfer-")]
    mis = {kind:[[q["scan"] for q in rows["beam"]["rows"] if q["kind"]==kind and not q["ok"][j]]
               for j in range(5)] for kind in ("beat","setting")}
    return dict(slopes=slopes,contrast=contrast,miss=mis,flags=flags,
                integration=max(max(z["levels"][-1]["gap"],z["change"]) for z in loops),
                transfers=max(z["rows"][-1]["error"] for z in finite),
                rejected={str(n):sum(z["levels"][k]["gap"]>=2.e-10 for z in loops)
                          for k,n in enumerate((24,48,96,144))})


if __name__=="__main__":
    run("emitter-current",PARTS,FILES,evaluate,review)
