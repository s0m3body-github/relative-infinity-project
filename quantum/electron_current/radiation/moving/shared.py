"""Common periodic dispersion for atomic centres and radiation. Units m_e=c=hbar=1."""
from math import asin, pi, sqrt
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from . import current, ring
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from synthesis.relativity.parity import clocks

HERE = Path(__file__).parent
FILES = ring.FILES+[HERE/n for n in ("ring.py","emitter-ring.json","shared-protocol.md",
                                      "shared-push.json","test_shared.py")]
EXP = (0,16,18,19,20,21,22,23,24,25,26,28)
PARTS = ["tests","triangle-0","triangle-1","triangle-2"]+[
    f"motion-{ion}-{j}-{d}-{n}" for ion in range(3) for j in (0,1) for d in (1,3) for n in EXP]


def triangle(j):
    c = current.WEIGHTS[j]
    rng = np.random.default_rng(39204)
    p,k = rng.uniform(-pi,pi,size=(2,65536,3))
    def band(x):
        return np.linalg.norm(current.symbol(x,1.,c)[0],axis=-1)
    w = band(k)
    e = band(p)
    final = band(p-k)
    wrap = np.any(abs(p-k)>pi,axis=1)
    rows = []
    for m in (.001,.1,1.,10.,100.):
        slack = w+(final-e)*(final+e)/(np.hypot(m,final)+np.hypot(m,e))
        rows.append(dict(m=m,direct=float(slack[~wrap].min()),wrap=float(slack[wrap].min())))
    z = np.array([.5,0.,0.])
    col = float(band(z)+np.hypot(.001,band(z))-np.hypot(.001,band(2*z)))
    good = (col<0)==(j==2) and (j==2 or all(min(t["direct"],t["wrap"])>0 for t in rows))
    return dict(c=c,rows=rows,collinear=col,wrapped=int(wrap.sum()),flags=[] if good else ["triangle"])


def state(m,h,d,c,b):
    # z=sin^2(h p_i/2) for d identical components.
    def terms(z):
        r = 4*d*z*(1+c*z)**2
        rp = 4*d*(1+c*z)*(1+3*c*z)
        t = r+(m*h)**2
        a = (1-z)*(1+3*c*z)**2
        da = (1+3*c*z)*(6*c-1-9*c*z)
        return a*r/t, da*r/t+a*rp*(m*h)**2/t**2, sqrt(t)/(h*m), rp/(2*t)
    top = brentq(lambda z: terms(z)[1],0.,1.,xtol=1.e-25)
    peak = sqrt(terms(top)[0])
    if peak<=b:
        return dict(peak=peak,ready=False)
    z = brentq(lambda y: terms(y)[0]-b*b,0.,top,xtol=1.e-25)
    v2,der,g,dlog = terms(z)
    p = 2*asin(sqrt(z))/h
    return dict(peak=peak,ready=True,speed=sqrt(v2),component=p,G=g,
                dlog_db=2*b*dlog/der)


def change(p,step,h,c):
    """K(p+step)^2 - K(p)^2, stable even when the frequency is tiny."""
    q = h*p/2
    t = h*step/2
    x,y = np.sin(q)**2,np.sin(q+t)**2
    return (4/h**2)*np.sum(np.sin(2*q+t)*np.sin(t)*
                           (1+2*c*(x+y)+c*c*(x*x+x*y+y*y)),axis=-1)


def profile(d):
    return np.array([1.,0.,0.]) if d==1 else np.ones(3)


def width(m,gap,h,d,c,v,n):
    # Photon momentum in units of the internal transition, unlike p.
    p = profile(d)*v["component"]
    E = (m+gap)*v["G"]
    b = v["speed"]*profile(d)/sqrt(d)
    k,wt = ring.f.sphere(n,True)
    u = 1/(v["G"]*(1-k@b))
    for j in range(5):
        photon = k*u[:,None]
        K,C,_,_ = current.symbol(photon,h*gap,c)
        y = np.linalg.norm(K,axis=1)
        direction = K/y[:,None]
        step = -gap*photon
        cost = change(p,step,h,c)/gap-(2*m+gap)
        Eg = np.sqrt(E**2+gap*cost)
        _,_,current_p,_ = current.symbol(p+step,h,c)
        residual = y+cost/(E+Eg)
        slope = ring.f.dot(direction,C*k)-ring.f.dot(current_p,k)/Eg
        if j<4:
            u -= residual/slope
    face = np.roll(C,1,axis=1)*np.roll(C,2,axis=1)
    B = .5*ring.f.dot(1-direction**2,face*face)
    rate = (m/(m+gap))*wt*u*u*y*B*(1-direction@b)**2*E/(Eg*slope)
    if min(slope)<=0 or min(u)<=0 or max(abs(residual))>1.e-11:
        raise ArithmeticError("low shell")
    return float(rate.sum()),float(max(abs(residual)))


def ion(i,m,h,d,c):
    row = ring.IONS[i]
    gamma = row["gamma"][0]
    b = sqrt(1-gamma**-2)
    gap = row["gap_eV"][0]/ring.ELECTRON
    v = state(m+gap,h,d,c,b)
    if not v["ready"]:
        return v
    quiet = dict(G=1.,speed=0.,component=0.)
    rates,errors = [],[]
    for n in (32,64):
        moving,a = width(m,gap,h,d,c,v,n)
        rest,z = width(m,gap,h,d,c,quiet,n)
        rates.append(moving/rest)
        errors.extend([a,z])
    G = v["G"]
    soft = gamma**2/G**3
    tau,u = next(iter(row["theory"].values()))
    def score(order):
        factor = (G/gamma)**(order-3)/rates[-1]
        slope = factor*(order*v["dlog_db"]/(b*gamma**3)-(order-1)/gamma)
        return ring.score(row,tau,u,factor,slope)
    return dict(v,rate=rates[-1],soft=soft,change=abs(rates[0]/rates[1]-1),
                defect=max(errors),relative=abs(rates[-1]/soft-1),
                primary=score(3),control=score(5))


def absorption(v,d,c,h,m,rest,sign):
    p = v["component"]*profile(d)
    r = rest*1.e6*(2*pi*ring.HBAR)/ring.ELECTRON
    # Invert the small photon dispersion for K parallel to the motion.
    def equation(f):
        y = f*r
        a = y*h/(2*sqrt(d))
        z = a
        for _ in range(3):
            z = a/(1+c*z*z)
        k = sign*(2*asin(z)/h)*profile(d)
        return 2*v["G"]*f-2+(y*y-change(p,k,h,c))/(m*r)
    return brentq(equation,.1,3.,xtol=1.e-15)


def lithium(m,h,d,c):
    ref = clocks.lithium("proper",0.)
    b = ref["beta"]
    v = state(m,h,d,c,b)
    if not v["ready"]:
        return v
    def score(factor):
        return clocks.reading(1.e9*(factor-1),ref["observed"],ref["sigma"])
    ratio = (1+b)/(1-b)
    u = b
    for _ in range(3):
        q = state(m,h,d,c,u)
        p = absorption(q,d,c,h,m,546455143.,1)
        a = absorption(q,d,c,h,m,546474960.7,-1)
        err = p/a/ratio-1
        u -= err*(1-u*u)/2
    return dict(v,decision=score(1/(v["G"]*sqrt(1-b*b))),finite=score(sqrt(p*a)),
                fitted_speed=u,ratio_error=err,standard=ref["z"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_shared")
    if part.startswith("triangle"):
        return triangle(int(part[-1]))
    _,idx,j,d,n = part.split("-")
    i,d,n = int(idx),int(d),int(n)
    h,c = 2.**-n,current.WEIGHTS[int(j)]
    masses = (12700.,12800.,12900.) if i==2 else ring.MASS
    rows,flags = [],[]
    for m in masses:
        row = lithium(m,h,d,c) if i==2 else ion(i,m,h,d,c)
        if row["ready"]:
            if i==2:
                if abs(row["ratio_error"])>1.e-12 or row["decision"]["predicted"]>1.e-5:
                    flags.append("resonance")
            elif row["change"]>1.e-9 or row["relative"]>1.e-8:
                flags.append("width")
        if n==0 and row["ready"]:
            flags.append("speed")
        rows.append(dict(row,mass=m))
    return dict(ion=i,d=d,c=c,n=n,rows=rows,flags=flags)


def review(rows):
    results = [v for k,v in rows.items() if k.startswith("motion-")]
    all_ions = [r for v in results if v["ion"]<2 for r in v["rows"] if r["ready"]]
    all_li = [r for v in results if v["ion"]==2 for r in v["rows"] if r["ready"]]
    groups = []
    for j in (0,1):
        for d in (1,3):
            for i in range(3):
                cells = [rows[f"motion-{i}-{j}-{d}-{n}"]["rows"] for n in EXP]
                def ok(r,primary=True):
                    key = ("decision" if primary else "finite") if i==2 else (
                           "primary" if primary else "control")
                    return r["ready"] and r[key]["pass"]
                groups.append(dict(j=j,d=d,i=i,
                    impossible=[n for n,cell in zip(EXP,cells) if not cell[1]["ready"]],
                    central=[n for n,cell in zip(EXP,cells) if ok(cell[1])],
                    control=[n for n,cell in zip(EXP,cells) if ok(cell[1],False)],
                    all_mass=[n for n,cell in zip(EXP,cells) if all(map(ok,cell))]))
    boundaries = [next((n for n in EXP if all(n in g["all_mass"] for g in groups if g["j"]==j)),None)
                  for j in (0,1)]
    return dict(groups=groups,first=boundaries,defect=max(z["defect"] for z in all_ions),
                change=max(z["change"] for z in all_ions),soft=max(z["relative"] for z in all_ions),
                finite_ppb=max(abs(z["decision"]["predicted"]-z["finite"]["predicted"]) for z in all_li),
                flags=[] if None not in boundaries and boundaries[1]<boundaries[0] else ["grid"])


if __name__=="__main__":
    run("emitter-shared",PARTS,FILES,evaluate,review)
