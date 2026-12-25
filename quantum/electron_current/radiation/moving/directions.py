"""Rational upper certificates and a separate numerical inversion at fixed velocity."""
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path
import numpy as np
from . import shared as s
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = s.FILES+[HERE/n for n in ("shared.py","emitter-shared.json","directions-protocol.md",
                                    "directions-push.json","test_directions.py")]
PARTS = ["tests"]+[f"bound-{i}-{j}" for i in range(3) for j in (0,1)]+[
    f"sample-{i}-{j}-{k}" for i in range(3) for j in (0,1) for k in range(8)]
POWERS = (24,20)
MASSES = (420001,420001,12900)


def data(i):
    if i==2:
        p,a,r,t = map(F,("777210326.98","384225534.98","546455143.0","546474960.7"))
        b = (p*t-a*r)/(p*t+a*r)
        y = p*a/(r*t)
        var = y*((F("1.25")/p)**2+(F("1.6")/a)**2+(F(".43")/r)**2+(F(".43")/t)**2)/4
        low = 1-F(2,10**9)
        good = 1<y<(1+F(16,10**10))**2 and var>F(4,10**18)
        return b*b,1/low**2,good,[-2.,0.]
    row = s.ring.IONS[i]
    gamma = F(str(row["gamma"][0]))
    y,stat,sys = (F(str(k)) for k in row["lab"])
    tau = F(str(next(iter(row["theory"].values()))[0]))
    ratio = F(1001,1000)
    # The envelope includes both energy and velocity choices and quadrature allowance.
    eps = F(1,10**7)
    edges = [tau*gamma/(1+eps),tau*gamma*ratio**5/(1-eps)]
    good = all((y-z)**2<4*(stat**2+sys**2) for z in edges)
    return 1-1/gamma**2,ratio**2,good,list(map(float,edges))


def bound(i,j,coarser=0):
    b2,ratio2,ok,edges = data(i)
    cap2 = ratio2/(1-b2)
    c = F(j,6)
    u = F(MASSES[i],2**(POWERS[j]-coarser))**2
    goal = u*(cap2-1)

    def radius(z):
        return 4*z*(1+c*z)**2

    lo,hi = F(0),F(1,10)
    for _ in range(96):
        z = (lo+hi)/2
        if radius(z)<goal:
            lo = z
        else:
            hi = z
    # A decreases on this interval. A(hi) bounds A(z_goal) below.
    a = (1-hi)*(1+3*c*hi)**2
    diff = a*(cap2-1)-b2*cap2
    flags = []
    if not (radius(lo)<=goal<=radius(hi) and diff>0):
        flags.append("axis")
    if not ok:
        flags.append("measurement")
    return dict(b2=str(b2),cap2=str(cap2),z_upper=str(hi),z_lower=str(lo),goal=str(goal),
                margin=str(diff),screen=edges,flags=flags)


def solve(i,j,n):
    # Solve separately for the three canonical momenta by iterating the energy.
    # A component has h*p_i=2s, h*E*v_i=2*f(s)*f'(s).
    m = MASSES[i]
    h = 2.**-POWERS[j]
    c = j/6
    beta = sqrt(float(data(i)[0]))
    target = n*beta
    E = np.full(len(n),m*h/sqrt(1-beta**2))
    q = target*E[:,None]
    for _ in range(84):
        for _ in range(3):
            _,_,D,J = s.current.symbol(q,1.,c)
            q -= (D-E[:,None]*target)/J
        K,_,D,_ = s.current.symbol(q,1.,c)
        E = np.sqrt((m*h)**2+np.sum(K*K,axis=1))
    v = D/E[:,None]
    axis = s.state(m,h,1,c,beta)["G"]
    return E/(h*m),q,float(np.max(abs(v-target))),axis


def sample(i,j,k):
    t = np.arange(k,8192,8)+.5
    x = 1-t/4096
    phi = (3-sqrt(5))*pi*t
    r = np.sqrt(1-x*x)
    n = np.stack([r*np.cos(phi),r*np.sin(phi),x],axis=1)
    g,p,err,axis = solve(i,j,n)
    tilt = np.linalg.norm(np.cross(n,p),axis=1)/np.linalg.norm(p,axis=1)
    maximum = float(max(g))
    flags = []
    if maximum>axis+1.e-12 or err>=1.e-11 or np.max(np.sin(p/2)**2)>.1:
        flags.append("orientation")
    return dict(count=len(n),minimum=float(min(g)),maximum=maximum,axis=axis,error=err,
                largest_sine=float(max(tilt)),direction=n[g.argmax()].tolist(),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_directions")
    k,*args = part.split("-")
    return (sample if k=="sample" else bound)(*map(int,args))


def review(rows):
    groups = []
    for i in range(3):
        for j in (0,1):
            v = [rows[f"sample-{i}-{j}-{k}"] for k in range(8)]
            groups.append(dict(i=i,j=j,screen=rows[f"bound-{i}-{j}"]["screen"],
                               count=sum(t["count"] for t in v),axis=v[0]["axis"],
                               largest=max(t["maximum"] for t in v),error=max(t["error"] for t in v),
                               largest_sine=max(t["largest_sine"] for t in v)))
    return dict(groups=groups,flags=[] if all(g["count"]==8192 for g in groups) else ["sample"])


if __name__=="__main__":
    run("emitter-directions",PARTS,FILES,evaluate,review)
