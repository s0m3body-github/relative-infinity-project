"""Velocity, composition and spatial equilibrium checks on the frozen predictions."""
from . import scheduled,scalar_speed as speed,composition as m,cancellation as p
from . import slow_history as h,carrier as c
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from functools import lru_cache
from rip_queue.data import sha

ARCHIVE = scheduled.AREA/"scalar_speed_results.json"


@lru_cache(maxsize=1)
def archive():
    return json.loads(ARCHIVE.read_bytes())["rows"]


def richardson(values):
    out = [values[-1]]
    for j in range(1,len(values)):
        f = 4**j
        values = [(f*b-a)/(f-1) for a,b in zip(values,values[1:])]
        out.append(values[-1])
    return out


def small(shape,law,L):
    record = archive()[f"boost_{shape}_{law}_{L}_96"]["root"]
    slopes = record["slopes"][:3]
    pairs = []
    for v in (.0025,.00125):
        pair = [speed.sample(speed.TYPES[shape],speed.LOAD[law],L,96,sign*v,speed.SPEEDS["root"])["P"]
                for sign in (1,-1)]
        slopes.append((pair[0]-pair[1])/(2*v))
        pairs.append(pair)
    last = richardson(slopes)
    S = record["S"]
    return dict(pairs=pairs,slopes=slopes,limits=last,previous=richardson(slopes[:-1]),
        ratio=S/last[-1],error=abs(last[-1]-last[-2]),old_change=abs(S/last[-1]-record["ratio"]),
        corrected=(last[-1]-S-2*record["boundary"])/last[-1])


def curvature(g,pair,load):
    sol = g.solve(pair,load)
    angles = np.asarray(pair)
    def matrices(y):
        _,J,H,_ = g.residual(y,angles,load,np.ones(2),0.)
        return J,H
    J,H = matrices(sol.y)
    lu = p.lu_factor(J)
    def solve(rhs):
        return p.lu_solve(lu,rhs)
    def U(a,b):
        x = np.zeros_like(H)
        x[[0,2*g.n]] = [a/4,b/4]
        return x
    ratio = -sol.w[0]/sol.w[1]
    prime = solve(U(1.,ratio))
    A,B,w = g.split(prime)
    jp,hp = matrices(sol.y+prime)
    jm,hm = matrices(sol.y-prime)
    dj = .5*(jp-jm)
    z = solve(-H)
    dz = solve(.5*(hm-hp)-dj@z)
    change = dz[-2:]/sol.w-z[-2:]*w/sol.w**2
    cp = change[1]-change[0]
    r2 = -(w[0]+w[1]*ratio)/sol.w[1]
    aa,bb,_ = g.split(solve(U(0.,r2)-dj@prime))
    derivative = float(8*g.W@np.sum(sol.A*A-sol.B*B,axis=0))
    second = float(8*g.W@np.sum(A*A+sol.A*aa-B*B-sol.B*bb,axis=0))
    prediction = float(-w[0]*sol.contrast-sol.w[0]*cp)
    return dict(pair=list(pair),load=float(load),E=sol.energy,C=sol.contrast,prime=float(cp),
        tangent=derivative,curvature=second,prediction=prediction,error=abs(second-prediction),
        tangent_error=abs(derivative+sol.w[0]*sol.contrast),w=sol.w.tolist())


def primary(order):
    g = p.Grid(384,order)
    ref = g.solve(p.BASE,m.INFERRED)
    row = curvature(g,p.BASE,m.INFERRED)
    checks = []
    for step in (.04,.02,.01,.004):
        lo,hi = [m.match(g,p.BASE[0]+k*step/4,m.INFERRED,ref) for k in (-1,1)]
        checks.append(dict(step=step,prime=(hi["C"]-lo["C"])/(2*step),
            curvature=(hi["delta"]+lo["delta"])/step**2,
            energy_error=max(abs(hi["dE"]),abs(lo["dE"]))))
    return dict(**row,checks=checks)


def search(a,order):
    g = p.Grid(384,order)
    def roots(b):
        pair = (a,b)
        def C(load):
            return g.solve(pair,load).contrast
        knots = (.001,.004,.016,.05,.125,.25,.5,.75,1.)
        clock = [C(x) for x in knots]
        found = []
        for i in range(len(knots)-1):
            if clock[i]*clock[i+1]<0:
                x = p.brentq(C,knots[i],knots[i+1],xtol=1.e-10)
                found.append(curvature(g,pair,x))
        return dict(second=b,clock=clock,roots=found)
    grid = [roots(i/100) for i in range(round(100*a)+5,106,5)]
    both = []
    for x,y in zip(grid,grid[1:]):
        if len(x["roots"])!=1 or len(y["roots"])!=1:
            continue
        if x["roots"][0]["curvature"]*y["roots"][0]["curvature"]>=0:
            continue
        def second(b):
            values = roots(b)["roots"]
            if len(values)!=1:
                raise ArithmeticError("branch count changed")
            return values[0]["curvature"]
        try:
            b = p.brentq(second,x["second"],y["second"],xtol=1.e-8)
            both.append(roots(b))
        except ArithmeticError as e:
            both.append(dict(unresolved=str(e)))
    return dict(grid=grid,candidates=both)


def frozen(kind,n,order):
    g = p.Grid(48,order)
    src = c.initial(n,"base","low",0.,.5)
    times = np.arange(961)/4
    rates,signal = [],[]
    seed = None
    for j,t in enumerate(times):
        if j:
            c.advance(src,n//4)
        mid = len(src.x)//2
        signal.append(src.z[:,:,mid].sum(axis=1))
        offset = src.phi[mid]
        if kind=="full":
            offset = CubicSpline(np.arange(mid+1)/n,np.r_[src.phi[mid:],src.phi[0]])(g.x)
        sol = g.solve(p.BASE,0.,offset=offset,seed=seed)
        seed = sol.y
        rates.append(sol.w)
    reference = h.q.phase_trace(signal)
    phases = cumulative_trapezoid(np.stack(rates).T,times,axis=1,initial=0.)
    out = {}
    for s in h.PPM:
        ticks = phases[0]*s/(2*np.pi)
        ends = np.arange(int(ticks[-1])+1)
        intervals = np.diff(np.interp(ends,ticks,phases[1]))
        drift = intervals/intervals[0]-1.
        start = np.interp([0.,1.,14.,15.],reference[0]/(2*np.pi),times)
        a,b = [np.diff(np.interp(start,times,row)) for row in phases]
        out[str(s)] = dict(ppm=1.e6*float(drift[np.argmax(abs(drift))]),
            clock14=1.e6*float((b[2]/a[2])/(b[0]/a[0])-1),cycle=int(np.argmax(abs(drift))))
    ratio = np.array(rates)[:,1]/np.array(rates)[:,0]
    return dict(clock=out,profile_ppm=(1.e6*(ratio/ratio[0]-1)).tolist())


def trial(key):
    kind,*args = key.split("_")
    if kind=="primary":
        return primary(int(args[0]))
    if kind=="search":
        return search(float(args[0]),int(args[1]))
    a,b,n = args
    if kind=="frozen":
        return frozen(a,int(b),int(n))
    if kind=="small":
        return small(a,b,int(n))
    return speed.force(float(a),speed.SPEEDS["root"],int(n),speed.old.SLOPE[b])


def gradient(rows,slope,n,t):
    pair = []
    for name in ("0.60","0.85"):
        rec = (rows[f"force_{name}_{slope}_{n}"] if n>96 else
               archive()[f"force_{name}_root_384_{n}"][slope])
        v = rec["motion"][t]
        mass = rows[f"small_{name}_inferred_384"]["limits"][-1]
        pair.append(dict(impulse=v["charge"]/mass,**v["acc8"]))
    return {k:x-pair[1][k] for k,x in pair[0].items()}


def reduce(rows,flags):
    out,groups,scan = {},{},{}
    for k,row in rows.items():
        if "lost" in row:
            continue
        if k.startswith("small"):
            _,shape,law,L = k.split("_")
            groups.setdefault(law+"_"+L,{})[shape] = row
        if k.startswith("search"):
            roots = [r for x in row["grid"] for r in x["roots"]]
            scan[k] = dict(count=len(roots),candidates=row["candidates"],
                nearest=min(roots,key=lambda r:abs(r["curvature"])) if roots else None,
                max_error=max([x["error"] for x in roots] or [0.]))
            if scan[k]["max_error"]>1.e-9:
                flags.append(k+" curvature")
    for tag,d in groups.items():
        singles = [v["ratio"] for k,v in d.items() if len(speed.TYPES[k])==1]
        out[tag] = dict(count=len(d),spread=max(singles)-min(singles) if singles else None,
            unit=max(abs(v["ratio"]-1) for v in d.values()),closure=max(abs(v["corrected"]) for v in d.values()),
            old_change=max(v["old_change"] for v in d.values()),error=max(v["error"] for v in d.values()))
    force = {}
    try:
        for t in ("8","16","24","32","40"):
            hist = {}
            for n in (24,48,96,192,384):
                x,y = [gradient(rows,s,n,t) for s in ("weak","faint")]
                hist[str(n)] = dict(weak=x,faint=y,limit={k:(16*y[k]-x[k])/15 for k in y})
            estimates = {}
            for name in y:
                values = [v["limit"][name] for v in hist.values()]
                estimates[name] = dict(last_change=abs(values[-1]-values[-2]),
                    second=[(4*b-a)/3 for a,b in zip(values,values[1:])],
                    fourth=richardson(values[-3:])[-1],previous=richardson(values[-4:-1])[-1])
            force[t] = dict(grids=hist,estimates=estimates)
    except KeyError as e:
        flags.append("missing gradient "+str(e))
    return dict(masses=out,force=force,search=scan)


if __name__=="__main__":
    scheduled.study("speed-review","speed_review",{**speed.old.SOURCES,**m.SOURCES,
        "moving":sha(ARCHIVE),"speed":sha(scheduled.AREA/"scalar_speed.py"),
        "slow":sha(scheduled.AREA/"slow_history.py")},trial,reduce)
