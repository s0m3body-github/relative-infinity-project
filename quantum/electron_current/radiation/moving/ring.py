"""Laboratory lifetimes, sign of a hard-photon channel and kinematic controls."""
import json
from math import hypot, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import current as c
from . import flight as f
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = c.FILES+[HERE/path for path in ("current.py","bismuth.json","ring-protocol.md",
    "ring-push.json","test_ring.py","emitter-current.json")]
DATA = json.loads((HERE/"bismuth.json").read_text())
IONS = DATA["ions"]
MASS = (350000.,380000.,420000.)
ELECTRON = float(f.hydrogen.atom.ME*f.hydrogen.atom.C**2)/1.602176634e-19
HBAR = float(f.hydrogen.atom.HBAR)/1.602176634e-19
SPACING = ("unit","half","fine","below","above","tiny")
PARTS = ["tests","faster"]+[
    f"hard-{i}-{m}-{j}-{k}" for i in range(2) for m in range(3)
    for j in range(3) for k in range(len(SPACING))]+[
    f"clock-{i}-{j}-{a}" for i in range(2) for j in range(3) for a in range(4)]


def spectroscopy(row):
    # Eq. 10 with theoretical bound g, independent nuclear moment and measured line.
    spin = DATA["I"]
    mu,emu = DATA["mu_nuclear_magnetons"]
    g,eg = row["bound_g"]
    e,de,ee = row["gap_eV"]
    unit = 1/(float(f.hydrogen.atom.MP_OVER_ME)*spin)
    diff = g-mu*unit
    rate = (f.ALPHA/(3*HBAR))*(e**3/ELECTRON**2)*spin/(2*spin+1)*diff**2
    tau = 1/(rate*row["seconds"])
    return tau, tau*hypot(3*de/e,3*ee/e,2*eg/diff,2*emu*unit/diff)


def score(row,tau,error,factor,derivative):
    observed,stat,sys = row["lab"]
    budget = (stat,sys,error*abs(factor),tau*abs(derivative)*row["gamma"][1])
    residual = factor*tau-observed
    sigma = hypot(*budget)
    return {"predicted":tau*factor,"signed":residual,"scale":sigma,"z":residual/sigma,
            "pass":abs(residual)<=2*sigma,"linear":abs(residual)<=2*sum(budget)}


def critical(b,m):
    return pi/2*(1-4/pi**2)/(m/sqrt(1-b*b)*(b-2/pi))


def energy(u,n,b,m,h,weight,gap):
    """Two signed shell functions, scaled by h. The ion velocity points along +x."""
    v = np.asarray(n)*u
    g = (m+gap)*h/sqrt(1-b*b)
    w = np.linalg.norm(c.symbol(v,1.,weight)[0])
    recoil = u*u-2*g*b*v[0]-gap*(2*m+gap)*h*h
    post = sqrt((m*h)**2+(g*b-v[0])**2+float(v[1:]@v[1:]))
    return float(w+(recoil-w*w)/(2*g)),float(w+recoil/(g+post)),float(g-w)


def rays(b,m,h,weight,gap):
    """First-zone survey. Positive-to-negative brackets are independent witnesses."""
    results = []
    for name,v in (("axis",(1,0,0)),("back",(-1,0,0)),("tilt",(20,1,0)),
                   ("face",(1,1,0)),("body",(1,1,1))):
        n = np.asarray(v)/np.linalg.norm(v)
        end = pi/max(abs(n))
        def val(u):
            return energy(u,n,b,m,h,weight,gap)
        high = val(end)
        roots = []
        for j in (0,1):
            if val(.1)[j]>0 and high[j]<0:
                u = brentq(lambda y: val(y)[j],.1,end,xtol=1.e-14)
                roots.append([u,*val(u)])
        results.append(dict(ray=name,edge=high,roots=roots))
    return results


def survey(b,m,h,weight,gap,count):
    # Original, unsquared energy on the cube, including oblique directions.
    sample = np.arange(count)+.5
    x = 1-sample/count
    phi = sample*pi*(3-sqrt(5))
    r = np.sqrt(1-x*x)
    n = np.stack((x,r*np.cos(phi),r*np.sin(phi)),axis=1)
    g = (m+gap)*h/sqrt(1-b*b)
    minimum = np.inf
    hits = np.zeros(count,bool)
    best = None
    for s in np.linspace(.05,1.,81):
        u = pi*s/np.max(abs(n),axis=1)
        p = n*u[:,None]
        w = np.linalg.norm(c.symbol(p,1.,weight)[0],axis=1)
        recoil = u*u-2*g*b*p[:,0]-gap*(2*m+gap)*h*h
        post = np.sqrt((m*h)**2+(p[:,0]-g*b)**2+(p[:,1:]**2).sum(axis=1))
        slack = (w+recoil/(g+post))/u
        hits |= slack<0
        j = int(slack.argmin())
        if slack[j]<minimum:
            minimum = slack[j]
            best = p[j].tolist()
    return dict(count=count,minimum=float(minimum),negative=int(hits.sum()),location=best)


def hard(i,mi,j,k):
    row = IONS[i]
    g = row["gamma"][0]
    b = sqrt(1-g**-2)
    m = MASS[mi]
    hc = critical(b,m)
    h = (1.,.5,1/512,.99*hc,1.01*hc,1/65536)[k]
    weight = c.WEIGHTS[j]
    predicted = weight==0 and h>hc
    flags = []
    trials = []
    for gap in (0.,row["gap_eV"][0]/ELECTRON):
        lines = rays(b,m,h,weight,gap)
        for q in lines:
            roots = q["roots"]
            if len(roots)==1 or (roots and (abs(roots[0][0]-roots[1][0])>1.e-10
                                or any(max(abs(x[1]),abs(x[2]))>1.e-11 or x[3]<=0 for x in roots))):
                flags.append("branch")
            if q["ray"]=="axis" and bool(roots)!=predicted:
                flags.append("threshold")
            if q["ray"]=="back" and roots:
                flags.append("direction")
        samples = [survey(b,m,h,weight,gap,n) for n in (256,4096)]
        if not predicted and any(q["negative"] for q in samples):
            flags.append("off-axis")
        trials.append(dict(gap=gap,rays=lines,samples=samples))
    return dict(index=i,speed=b,mass=m,weight=weight,spacing=h,critical=hc,
                predicted=predicted,trials=trials,flags=flags)


def low(gamma,m,gap,h,weight,axis,order):
    """Only the low-frequency shell. No extrapolation of the point moment to the zone edge."""
    beta = sqrt(1-gamma**-2)
    b = beta*np.array(f.AXES[axis])/np.linalg.norm(f.AXES[axis])
    x = gap/(m+gap)
    n,wt = f.sphere(order,True)
    p = n@b
    u = (1-x/2)/(gamma*(1-p))
    for j in range(5):
        if gap:
            K,C,_,_ = c.symbol(n*u[:,None],h*gap,weight)
            y = np.linalg.norm(K,axis=1)
            d = K/y[:,None]
        else:
            y,d,C = u,n,np.ones_like(n)
        F = y-u*p+x*(u*u-y*y)/(2*gamma)-(1-x/2)/gamma
        slope = (1-x*y/gamma)*f.dot(d,n*C)+x*u/gamma-p
        if j<4:
            u -= F/slope
    if max(abs(F))>1.e-11 or min(slope)<=0 or max(u)>4:
        raise ArithmeticError("low shell")
    face = np.roll(C,1,axis=1)*np.roll(C,2,axis=1)
    B = .5*f.dot(1-d*d,face*face)
    rate = (1-x)*wt*B*u*u*y/slope
    return np.array([rate@(1-d@b)**2,rate.sum()/gamma**2])


def clock(i,j,axis):
    row = IONS[i]
    g,sg = row["gamma"]
    c0 = c.WEIGHTS[j]
    gap = row["gap_eV"][0]/ELECTRON
    trials = []
    for mass in MASS:
        for h in (1.,1/512,1/65536):
            levels = []
            for n in (16,32,72):
                rest = low(1.,mass,gap,h,c0,axis,n)
                levels.append((low(g,mass,gap,h,c0,axis,n)/rest).tolist())
            trials.append(dict(mass=mass,h=h,rates=levels))
    rate = np.array(trials[3]["rates"][-1])
    factor = 1/rate
    dr = np.array([1., -(4+1/g**2)*3/(4*g-1/g)**2])
    labels = ["comoving","laboratory"]
    comparisons = {}
    primary = next(iter(row["theory"]))
    flags = []
    for key,(t,u) in {**row["theory"],"Eq10":spectroscopy(row)}.items():
        r = {label:score(row,t,u,float(factor[k]),float(dr[k])) for k,label in enumerate(labels)}
        r["standard"] = score(row,t,u,g,1.)
        comparisons[key] = dict(rest=t,error=u,models=r)
        if key==primary and (not r["standard"]["pass"] or not r["comoving"]["pass"] or r["laboratory"]["pass"]):
            flags.append("decision")
    expected = np.array([1/g,(4*g-1/g)/3])
    diff = max(float(np.max(abs(np.array(z["rates"][-1])-z["rates"][-2]))) for z in trials)
    err = max(float(np.max(abs(np.array(z["rates"][-1])-expected))) for z in trials)
    if diff>=1.e-9 or err>=1.e-9:
        flags.append("low-frequency")
    return dict(i=i,j=j,axis=axis,uncertainty=sg,comparisons=comparisons,trials=trials,
                refinement=diff,limit=err,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_ring")
    if part=="faster":
        lines = [rays(.8,380000.,1.,c0,0.) for c0 in c.WEIGHTS]
        return dict(lines=lines,flags=[] if lines[1][0]["roots"] else ["speed"])
    kind,*args = part.split("-")
    return (clock if kind=="clock" else hard)(*map(int,args))


def review(rows):
    a = [z for key,z in rows.items() if key.startswith("hard-")]
    q = [z for key,z in rows.items() if key.startswith("clock-")]
    bracket = [abs(v) for z in a for t in z["trials"] for l in t["rays"] for r in l["roots"] for v in r[1:3]]
    return dict(clocks=[rows[f"clock-{i}-1-0"]["comparisons"] for i in (0,1)],
                betas=[rows[f"hard-{i}-1-0-0"]["speed"] for i in (0,1)],
                critical=[min(z["critical"] for z in a),max(z["critical"] for z in a)],
                crossings=[sum(bool(z["trials"][k]["rays"][0]["roots"]) for z in a) for k in (0,1)],
                unresolved=[sum(z["predicted"] and not z["trials"][0]["samples"][k]["negative"] for z in a)
                            for k in (0,1)],energy=max(bracket),refinement=max(z["refinement"] for z in q),
                limit=max(z["limit"] for z in q),count=len(a),flags=[] if len(q)==24 and len(a)==108 else ["size"])


if __name__=="__main__":
    run("emitter-ring",PARTS,FILES,evaluate,review)
