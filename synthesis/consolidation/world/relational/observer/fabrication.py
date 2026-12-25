"""An unobserved, fabricated driver speed. Entry time stays fixed."""
from fractions import Fraction as F
from math import sin,pi,cos
from . import velocity as vel, deadline, barrier, readiness
from ..reflector.batch import run, tests

HERE = vel.HERE
FILES = vel.FILES+readiness.FILES+[HERE/f for f in ("velocity.py","readiness.py",
    "test_fabrication.py","fabrication-protocol.md","fabrication-push.json","observer-retention.json")]
U = vel.U
V = readiness.U
G,CUT,D,J = deadline.config(1024)
E = D/4
RADII = (0,2,4,4.5,5,10)
TIMES = (10,12,14,16,20,24)
PARTS = ["tests","limits"]+[f"{s}-{i}" for i in range(len(RADII)) for s in
          ("history","shared",*[f"grid{k}" for k in range(10)])]


def margin(j,r):
    return CUT[j]-G[j]-E-F(r)/10**6


def nearest(j,side):
    return G[j+int(side>0)]-side*E


def duration(g,s):
    # Apply the unit-speed AGM bound to m and then change the clock.
    a,b = vel.population(s)
    c,d = vel.population(g)
    v,h = vel.speed(g)
    x,y = readiness.duration((a*V//d,vel.up(b*V,c)))
    return x*U//h,vel.up(y*U,v)


def early(g,s,t):
    if t<=16:
        return vel.bound(g,s,t)[:2]
    if duration(g,s)[1]>=t*V:
        raise ArithmeticError("late contact")
    return vel.speed(g) if s>g else (0,0)


def gap(j,r,t):
    # At fixed normalized time order by m. Cover the variation in the
    # prefactor and scaled time separately (see manuscript).
    d = F(r)/10**6
    a,b = CUT[j]-d,CUT[j]+d
    l = early(b,nearest(j,1),t)[0]
    h = early(a,nearest(j,-1),t)[1]
    error = (vel.speed(b)[1]-vel.speed(a)[0])*(1+2*t)
    return l-h-2*error


def shared(r,t):
    # Inward samples, identical other thresholds. With independent unknown
    # devices the critical threshold can differ across the two hypotheses.
    d = F(r)/10**6
    a,b = nearest(J,-1),nearest(J,1)
    pairs = [(g,g) for g in CUT]
    if d>E:
        pairs[J] = (CUT[J]-d,)*2
    else:
        pairs[J] = (CUT[J]-d,CUT[J]+d)
    def span(p):
        x,y = early(p[0],a,t)
        z,w = early(p[1],b,t)
        return max(y-z,w-x)
    width = max(map(span,pairs))
    return dict(span=width/U,ticks=width,common=width<=U//5,one_bank=d>E or d==0)


def contact(r,side,offset):
    g = CUT[J]+offset*F(r)/10**6
    s = nearest(J,side)
    branch = 1 if s>g else -1
    v = deadline.speed(g)
    a = 2*deadline.prob(s)/3
    d = duration(g,s)
    coarse,fine = [barrier.solve(a,v,h) for h in (.12,.012)]
    for z in (coarse,fine):
        z["error"] = max(abs(z["time"]-x/V) for x in d)
        z["ok"] = bool(z["energy"]<1.e-9 and z["edge"]==branch and z["error"]<.001)
    return dict(sample=side,threshold=offset,branch=branch,signed_distance=str(s-g),
                interval=d,coarse=coarse,fine=fine,flags=[] if fine["ok"] else ["contact"])


def grid(r,k):
    result = []
    d = F(r)/10**6
    for j in range(k,len(CUT),10):
        times = []
        for side in (-1,1):
            for offset in (-1,1):
                s,g = nearest(j,side),CUT[j]+offset*d
                times.append([int(s>g),*duration(g,s)])
        result.append(dict(j=j+1,margin=str(margin(j,r)),corners=times,
                           gaps=[gap(j,r,t) for t in TIMES]))
    return dict(data=result,flags=[])


def limits():
    sides = []
    for j,g in enumerate(CUT):
        nominal = vel.speed(g)
        a,b = vel.speed(nearest(j,-1)),vel.speed(nearest(j,1))
        sides.append((min(nominal[0]-a[1],b[0]-nominal[1]),j))
    u,j = min(sides)
    v = vel.speed(CUT[J])[0]
    return dict(delta=str(E),ppm=float(E*10**6),threshold=J+1,speed=v/U,
                tolerance=sides[J][0]/U,relative_ppm=10**6*sides[J][0]/v,
                uniform=u/U,limiting=j+1,tie=margin(J,E*10**6)==0,flags=[])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_fabrication")
    if part=="limits":
        return limits()
    op,i = part.split("-")
    r = RADII[int(i)]
    if op=="shared":
        return dict(witness=[shared(r,t) for t in TIMES],flags=[])
    if op=="history":
        trials = [contact(r,a,b) for a in (-1,1) for b in (-1,1)]
        return dict(trials=trials,flags=[j for j,z in enumerate(trials) if z["flags"]])
    return grid(r,int(op[4:]))


def review(rows):
    flags,table = [],[]
    for i,r in enumerate(RADII):
        data = [z for k in range(10) for z in rows[f"grid{k}-{i}"]["data"]]
        shared_rows = rows[f"shared-{i}"]["witness"]
        bad = sorted(z["j"] for z in data if [v[0] for v in z["corners"]]!=[0,0,1,1])
        values = [min(z["gaps"][l] for z in data) for l in range(len(TIMES))]
        status = ["yes" if a>U//5 else "no" if b["common"] else "open"
                  for a,b in zip(values,shared_rows)]
        upper = max(d[2] for z in data for d in z["corners"])/V
        if sorted(z["j"] for z in data)!=list(range(1,len(G))) or bool(bad)!=(r>4.5):
            flags.append(r)
        if any(a>U//5 and b["common"] for a,b in zip(values,shared_rows)):
            flags.append("inconsistent")
        table.append(dict(ppm=r,margin=float(margin(J,r)),bad=bad,latest_corner=upper,
                          guaranteed=status,lower=[z/U for z in values],
                          shared=[a["span"] for a in shared_rows]))
    trials = [t for z in rows.values() for t in z.get("trials",[])]
    return dict(table=table,velocity_scale=U,time_scale=V,times=TIMES,
                coarse_rejected=sum(not t["coarse"]["ok"] for t in trials),
                fine_energy=max(t["fine"]["energy"] for t in trials),
                fine_time=max(t["fine"]["error"] for t in trials),flags=flags)


if __name__=="__main__":
    run("observer-fabrication",PARTS,FILES,evaluate,review)
