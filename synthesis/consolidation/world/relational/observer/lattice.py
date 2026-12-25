"""Keep the identity, counter and acceptance width. Change the STOP interaction."""
from math import cos,sin,pi,sqrt
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from . import selection as prior, renew, cut, program as p, queries, tandem
from .isolation_ode import rhs
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = prior.FILES+[HERE/f for f in ("selection.py","snapshot-protocol.md",
    "snapshot-push.json","test_lattice.py","observer-selection.json")]
WIDTH = .25-.1*cos(pi*p.MID/180)
RATE = 3*pi/40
ALPHA = pi/20
BASE = pi/2-ALPHA*9.25
LIMIT = cos(ALPHA*WIDTH)**2
MASS = 8*LIMIT/3
OLD = (1389,181,1488,181,181,181,181,8,0)
NEW = (181,)*7+(8,0)
PARTS = ["tests","ideal","stage-survival","jitter","control"]+[
    f"depth-{n}" for n in range(9)]+[f"full-{i}" for i in range(44)]+[
    f"motion-{r}-{k}" for r in (0,127,204,310,352) for k in (0,1)]+[
    f"stop-{k}" for k in range(9)]


def bounds(k):
    a,b = renew.certify(10)["errors"][k]
    return a*cut.Z//renew.U,renew.up(b*cut.Z,renew.U)


def card(k):
    a,b = bounds(k)
    e = (a+b)/(2*cut.Z)
    stored = p.ORIENT[352].astype(float)
    stored[5] *= 1-e
    states = p.advance(p.H)
    matrix = (p.ORIENT@stored)[:,None]+states
    new = np.sin(BASE+ALPHA*matrix)**2
    old = p.target(np.sin(p.BASE+p.ALPHA*matrix)**2)
    aim = p.reference(352)
    errors = int(np.sum((new[352]>LIMIT)!=aim))
    previous = int(np.sum(aim!=old))
    other = float(LIMIT-new[:352].max())
    lo = cut.offset(1041074,100000)
    sides = [cut.position(352,n)-lo for n in range(p.H+1)]
    gap = min(min(abs(v+a),abs(v+b)) for v in sides)-4-(b-a)
    upper = [int(x+b+2<0) for x in sides]
    count = int(np.sum(aim!=upper))
    flags = [] if other>0 and gap>0 and errors==count==NEW[k] and previous==OLD[k] else [k]
    return dict(loss=e,old=previous,new=errors,other=other,ticks=gap,flags=flags)


def nominal(r):
    # All wrong rows are outside [0,WIDTH] modulo 20 by analytic bounds.
    f = queries.ordered(1024)[r]
    residues = np.arange(p.H+1)*f.numerator % f.denominator
    x = .25-.1*np.cos(2*pi*residues/f.denominator-pi/45)
    mass_ratio = np.cos(ALPHA*x)**2/LIMIT
    ref = p.reference(r)
    near = [int(i[np.argmin(abs(mass_ratio[i]-1))]) for i in
            (np.flatnonzero(ref==0),np.flatnonzero(ref==1))]
    actual = mass_ratio>1
    # Certify the closest location on each side by integer cosine brackets.
    gaps = [(cut.position(r,n)-cut.offset(1041074,100000))*(1-2*bit)-2
            for bit,n in enumerate(near)]
    slow = max(p.c.barrier.duration(1.,float(mass_ratio[n]-1)) for n in near)
    return dict(rank=r,near=near,ticks=min(gaps),slow=slow,margin=float(min(abs(mass_ratio-1))),
                flags=[] if min(gaps)>0 and slow<32 and np.all(actual==ref) else [r])


@njit
def flight(t,state,m,links):
    # The ten supply pairs are in the order of the matching scanner.
    y = state.reshape((14,6))
    f = rhs(t,state,m,links).reshape((14,6))
    spin = 2*(np.conj(y[0,2])*y[0,3]).imag
    for i in range(4,14):
        r = (y[i,0]-y[0,0]).real
        if abs(r)<1:
            w = RATE*(1+cos(pi*r))/2
            c = abs(y[i,2])**2-abs(y[i,3])**2
            f[0,2] -= w*c*y[0,3]
            f[0,3] += w*c*y[0,2]
            f[i,2] -= 1j*w*spin*y[i,2]
            f[i,3] += 1j*w*spin*y[i,3]
            dp = RATE*pi*sin(pi*r)*c*spin/2
            f[i,1] += dp
            f[0,1] -= dp
    return f.ravel()


def integrate(r,n,k,h):
    m = np.array([MASS,MASS,4/3,4/3]+[p.c.M/10]*10)
    y = np.zeros((14,6),complex)
    y[:4,:2] = [[1,-MASS],[-10,0],[-64,0],[36,-4/3]]
    y[0,2:4] = cos(BASE),sin(BASE)
    y[1,4],y[2,4] = sqrt(4.5),1.
    y[4:,0],y[4:,1] = -.5,m[4:]/2
    y[4:13,2] = 1.
    e = sum(bounds(k))/(2*cut.Z) if k>=0 else 0.
    y[9,2:4] = sqrt(1-e/2),sqrt(e/2)
    s = queries.ordered(1024)[r]
    angle = pi*(float(n*s%1)-1/90)
    y[13,2:4] = sqrt(.1)*cos(angle),sqrt(.1)*sin(angle)
    links = np.array([(3,0,1,0),(0,1,2,2),(3,2,3,2)],dtype=np.int64)
    t = [-1.,1.,9.,41.,92.,115.,130.]
    sol = solve_ivp(flight,(-1.,130.),y.ravel(),args=(m,links),method="DOP853",
              max_step=h,rtol=3.e-13,atol=3.e-15,t_eval=t)
    if not sol.success:
        raise ArithmeticError(sol.message)
    a = sol.y.T.reshape((-1,14,6))
    # Extra contact Hamiltonians vanish identically on this real preparation.
    u = np.array([tandem.budget(z,m,links) for z in a])
    defects = np.max(abs(u-u[0]),axis=0)
    ratio = (cut.position(r,n)-cut.offset(1041074,100000))/cut.Z+e
    bit = int(ratio<0)
    measured = abs(a[1,0,3])**2-LIMIT
    speed = a[-2:,2,1].real/m[2]
    cleared = abs(a[3,0,0]-a[3,1,0])
    pop = float(abs(a[4,2,5])**2)
    good = bool(abs(ratio)>1.e-10 and measured*ratio<0 and cleared>1 and
        max(abs(speed+bit))<1.e-5 and abs(pop-bit)<1.e-4 and
        defects[0]<2.e-5 and max(defects[1:])<1.e-8)
    return dict(r=r,n=n,depth=k,step=h,signed=ratio,observed=float(measured),
                speed=speed.tolist(),population=pop,clear=float(cleared),errors=defects.tolist(),ok=good)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_lattice")
    if part in ("ideal","stage-survival","control","jitter"):
        return queries.evaluate(part)
    mode,*a = part.split("-")
    i = int(a[0])
    if mode=="full":
        cases = [nominal(r) for r in range(i,353,44)]
        return dict(rows=cases,flags=[c["rank"] for c in cases if c["flags"]])
    if mode=="depth":
        return card(i)
    entry = (352,2478,i) if mode=="stop" else (i,nominal(i)["near"][int(a[1])],-1)
    runs = [integrate(*entry,h) for h in (.12,.025)]
    return dict(runs=runs,flags=[] if runs[-1]["ok"] else [part])


def review(rows):
    a = [
        c for k,v in rows.items() if k.startswith("full-") for c in v["rows"]]
    histories = [v["runs"] for v in rows.values() if "runs" in v and
                 isinstance(v["runs"],list) and v["runs"] and isinstance(v["runs"][0],dict)
                 and "step" in v["runs"][0]]
    return dict(old=[rows[f"depth-{k}"]["old"] for k in range(9)],
                new=[rows[f"depth-{k}"]["new"] for k in range(9)],
                coverage=len(a)*(p.H+1),min_ticks=min(z["ticks"] for z in a),
                slow=max(z["slow"] for z in a),closest=min(a,key=lambda z:z["margin"]),
                adverse=min(rows[f"depth-{k}"]["ticks"] for k in range(9)),
                coarse_rejected=[z[0] for z in histories if not z[0]["ok"]],
                fine_rejected=[z[1] for z in histories if not z[1]["ok"]],
                count=len(histories),flags=[] if len(a)==353 and len(histories)==19 else ["coverage"])


if __name__=="__main__":
    run("observer-lattice",PARTS,FILES,evaluate,review)
