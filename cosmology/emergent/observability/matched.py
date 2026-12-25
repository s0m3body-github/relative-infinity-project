"""Exact nonlinear and mass rotations with fourth-order composition of Fourier translations."""
import json
import sys
import unittest
from pathlib import Path
import math
import numpy as np
from scipy.integrate import quad
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

AREA = Path(__file__).parent
RECIPE = "observability-matched-run"
# angle, length, signed amplitude, gradual switch, angle mismatch in the occupied Kerr sector
CASES = {
    "primary": (.85,2.,.04,False,0.), "reverse": (.85,2.,-.04,False,0.),
    "half": (.85,2.,.02,False,0.), "quiet": (.85,2.,0.,False,0.),
    "wide": (.60,2.,.04,False,0.), "thin": (1.30,2.,.04,False,0.),
    "local": (.85,1.,.04,False,0.), "far": (.85,4.,.04,False,0.),
    "ramp": (.85,2.,.04,True,0.), "detune": (.85,2.,.04,False,.001),
}
EPS = dict(X=1.e-6, y=1.e-4)
FLOOR = 2.e-12


def drive(t, ramp):
    if not ramp or t >= .25:
        return 1.
    if t <= 0.:
        return 0.
    return .5*(1-math.cos(4*math.pi*t))


def rotate(z, lam, dt):
    power = np.abs(z)**2
    return z*np.exp(1j*dt*(lam*power+(1-lam)*power[::-1]))


def solve(a, L, delta, lam, n, box, sub=4, ramp=False):
    x = np.arange(-box*n, box*n)/n
    k = 2*np.pi*np.fft.fftfreq(len(x), 1/n)
    centre = box*n
    xi = centre+n
    near = np.abs(x)<=2
    tap = np.where(np.abs(x[near])==2,.5,1.)
    profile = np.sin(a)/np.cosh(x*np.sin(a)-.5j*a)
    z = np.stack((profile,profile.conj()))
    m1 = delta*np.tanh(x/L)
    dt = 1/(sub*n)
    b = 1/(2-2**(1/3))
    stages = (b,1-2*b,b)
    shift = {s:np.exp(-1j*dt*s*np.stack((k,-k))) for s in set(stages)}
    def mix(t, s):
        angle = (1+drive(t, ramp)*m1)*(.5*s*dt)
        return np.cos(angle), -1j*np.sin(angle)
    static = {s:mix(0.,s) for s in set(stages)}
    out = []
    assert (sub*n)%64==0
    for i in range(sub*n+1):
        if i%(sub*n//64)==0:
            den = np.abs(z)**2
            rho = den.sum(axis=0)
            q = rho.sum()
            dz = np.fft.ifft(1j*k*np.fft.fft(z))[:,centre]
            u,v = z[:,centre]
            f,g = den[:,centre]
            # The central mass is one even during the switch.
            port = u+v
            rate = (-dz[0]+dz[1]-1j*port
                    +1j*(u*(lam*f+(1-lam)*g)+v*(lam*g+(1-lam)*f)))
            z1 = np.conj(z[0,xi])*z[1,xi]
            out.append((np.sum(x*rho)/q, -(rate/port).imag/np.cos(a),q/n,abs(port),
                        np.sum(x[near]*rho[near]*tap)/sum(rho[near]*tap),
                        z1.real,z1.imag, np.sum(den[0]-den[1])/q))
        if i==n*sub:
            break
        t = i*dt
        for s in stages:
            co,si = mix(t+.5*s*dt,s) if ramp else static[s]
            z = rotate(z,lam,.5*s*dt)
            z = co*z+si*z[::-1]
            z = np.fft.ifft(shift[s]*np.fft.fft(z))
            z = co*z+si*z[::-1]
            z = rotate(z,lam,.5*s*dt)
            t += s*dt
    return dict(zip(("X","y","charge","amplitude","window","z1re","z1im","speed"),
                    np.array(out).T))


def analytic(a, L, delta, lam):
    # Independent quadrature from real stationary densities. No evolved fields used.
    s,c = math.sin(a),math.cos(a)
    def term(x, order):
        ch = math.cosh(2*x*s)
        den = ch+c
        if order==2:
            return 4*s*s/den/(L*math.cosh(x/L)**2)
        r = 2*s*s*(1+c*ch)/den**2
        derivative = -8*s**3*math.sinh(2*x*s)/den**2
        return math.tanh(x/L)*derivative*r
    def integral(order):
        return 2*quad(term,0.,64.,args=(order,),epsabs=1.e-14,epsrel=1.e-13)[0]
    return -lam*delta*integral(4)/(12*a), -delta*integral(2)/(4*a)


def trial(key):
    case,tag,grid = key.split("_")
    index = int(tag)
    a,L,delta,ramp,extra = CASES[case]
    if index:
        a += extra
    n = int(grid[1:])
    box = 48 if grid[0]=="b" else 32
    if grid[0]=="f":
        from .blind_fd import solve as fresh
        assert not ramp
        data = fresh(a,L,delta,index/24,n,box)
    else:
        data = solve(a,L,delta,index/24,n,box,8 if grid[0]=="t" else 4,ramp)
    data = {k:np.asarray(v,dtype=float) for k,v in data.items()}
    if not all(v.shape==(65,) and np.isfinite(v).all() for v in data.values()):
        raise ArithmeticError("nonfinite reading or incomplete time grid")
    data["raw"] = data["y"]*np.cos(a)
    return dict(a=a,L=L,delta=delta,lam=index/24,n=n,box=box,
                tap=float(min(data["amplitude"])/data["amplitude"][0]),
                drift=float(max(abs(data["charge"]-4*a))),initial_rate=float(data["raw"][0]),
                records={k:v.tolist() for k,v in data.items()})


def cost(gap, allowance, epsilon):
    if gap+allowance <= 2*epsilon:
        return 0
    if gap-allowance > 2*epsilon:
        return 1
    return None


def cover(vectors, eps):
    """Minimum labels for a finite set via partitions into compatible subsets."""
    from functools import lru_cache
    @lru_cache(None)
    def best(mask):
        if not mask:
            return 0
        bit = mask & -mask
        rest = mask ^ bit
        part = rest
        optimum = mask.bit_count()
        while True:
            keep = part | bit
            rows = vectors[[i for i in range(len(vectors)) if keep & (1<<i)]]
            if np.max(np.ptp(rows,axis=0)) <= 2*eps:
                optimum = min(optimum,1+best(mask ^ keep))
            if not part or optimum==1:
                return optimum
            part = (part-1)&rest
    return best((1<<len(vectors))-1)


def onset(c, estimates, errors):
    z = np.asarray(estimates)/c
    lo,hi = z-np.asarray(errors)/abs(c),z+np.asarray(errors)/abs(c)
    if np.min(lo)<=0:
        return {"pass":False if min(hi)<.95 or max(lo)>1.05 else None, "exponent":None}
    bounds = [math.log2(hi[0]**-1*lo[1])+4,math.log2(lo[0]**-1*hi[1])+4]
    ok = bool(min(lo)>=.95 and max(hi)<=1.05 and bounds[0]>=3.9 and bounds[1]<=4.1)
    miss = bool(min(hi)<.95 or max(lo)>1.05 or bounds[0]>4.1 or bounds[1]<3.9)
    return {"pass":True if ok else False if miss else None,"exponent":bounds}


def record(row, obs):
    return np.asarray(row["records"][obs])


def compare(rows,case,idx,flags):
    def get(i,g):
        if case=="detune" and i==0:
            return rows[f"primary_0_{g}"]
        return rows[f"{case}_{i}_{g}"]
    def contrast(g,obs):
        return record(get(idx,g),obs)-record(get(0,g),obs)
    grids = ["s32","s64","s128","b128"]
    primary = case in ("primary","reverse") and idx==8
    if primary:
        grids += ["t128","f32","f64","f128"]
    relevant = [get(i,g) for i in (0,idx) for g in grids]
    bad = [v for v in relevant if v["tap"]<.1 or v["drift"]>1e-8]
    panel = dict(quality=not bad,tag_bits=0,angle=get(idx,"s128")["a"],
                 raw_at_zero=float(contrast("s128","raw")[0]))
    if bad:
        flags.append(f"{case}/{idx} signal or charge")
    for obs,eps in EPS.items():
        d = {g:contrast(g,obs) for g in grids}
        ref = d["s128"]
        diff = {g:abs(d[g]-ref) for g in grids if g in ("s64","b128","t128","f128")}
        err = FLOOR + 4*np.maximum.reduce(list(diff.values()))
        conv = {}
        for method in (["s","f"] if primary else ["s"]):
            q,h,z = (d[method+str(n)] for n in (32,64,128))
            conv[method] = [float(max(abs(q-h))),float(max(abs(h-z)))]
        valid = not bad and all(y<x or max(x,y)<=FLOOR for x,y in conv.values())
        if not valid:
            flags.append(f"{case}/{idx} {obs} unresolved")
        D,U = np.maximum.accumulate(abs(ref)),np.maximum.accumulate(err)
        bits = [cost(v,u,eps) if valid else None for v,u in zip(D,U)]
        maybe = np.flatnonzero(D+U>2*eps)
        sure = np.flatnonzero(D-U>2*eps)
        panel[obs] = dict(bits=bits,final=bits[-1],D=float(D[-1]),U=float(U[-1]),
            first_possible=int(maybe[0]) if len(maybe) and valid else None,
            first_certain=int(sure[0]) if len(sure) and valid else None,convergence=conv,
            deltas={g:float(max(v)) for g,v in diff.items()},signed=ref.tolist(),errors=err.tolist())
        if primary and bits[-1] != int(obs=="X"):
            flags.append(f"{case} {obs} bit forecast")
        if obs=="y" and primary:
            a,L,delta,_,_ = CASES[case]
            c = -2*(1-math.cos(a))*(delta/L)**2/(9*math.cos(a))
            ix = np.array([4,8,16])
            est,unc = ref[ix]/(ix/64)**4,err[ix]/(ix/64)**4
            check = onset(c,est[:2],unc[:2])
            if not valid:
                check["pass"] = None
            if check["pass"] is not True:
                flags.append(f"{case} rate window")
            panel["rate_onset"] = dict(C=c,estimates=est.tolist(),bounds=unc.tolist(),**check)
        if obs=="X" and case not in ("ramp","detune","quiet"):
            a,L,delta,_,_ = CASES[case]
            c,acc = analytic(a,L,delta,idx/24)
            ix = np.array([4,8,16])
            est,unc = ref[ix]/(ix/64)**4,err[ix]/(ix/64)**4
            check = onset(c,est[:2],unc[:2])
            if not valid:
                check["pass"] = None
            if primary and check["pass"] is not True:
                flags.append(f"{case} quartic window")
            panel["onset"] = dict(C=c,acceleration=acc,estimates=est.tolist(),bounds=unc.tolist(),**check)
    for obs in ("window","z1im","z1re"):
        panel[obs] = contrast("s128",obs).tolist()
    if primary or case=="ramp":
        a,L,delta,_,_ = CASES[case]
        ix = np.array([2,4,8,16])
        if case=="ramp":
            c = analytic(a,L,delta,1/3)[0]*4*np.pi**2/15
            obs,power = "X",6
        else:
            s,v = np.sin(a),np.cos(a)
            den = np.cosh(2*s)+v
            dr = -8*s**3*np.sinh(2*s)/den**2
            rr = 2*s*s*(1+v*np.cosh(2*s))/den**2
            c = -delta*np.tanh(1/L)*dr*rr/3
            obs,power = "z1im",2
        panel["alternative"] = dict(observable=obs,power=power,C=float(c),
            estimates={g:(contrast(g,obs)[ix]/(ix/64)**power).tolist()
                       for g in grids if not g.startswith("f")})
    return panel


def reduce(rows, flags):
    out = {}
    for case in CASES:
        out[case] = compare(rows,case,8,flags)
    for idx in range(1,8):
        out[f"lambda_{idx}"] = compare(rows,"primary",idx,flags)
    symmetric = {}
    for obs,sign in (("X",-1),("y",1)):
        f,b = (out[k][obs] for k in ("primary","reverse"))
        diff = abs(np.array(f["signed"])-sign*np.array(b["signed"]))
        u = np.array(f["errors"])+np.array(b["errors"])
        symmetric[obs] = dict(worst=float(max(diff)),excess=float(max(diff-u)))
        if np.any(diff>u):
            flags.append(obs+" reversal")
    release = {}
    for case in ("primary","reverse"):
        a,L,delta,_,_ = CASES[case]
        x = np.arange(-4096,4096)/128
        den = 4*np.sin(a)**2/(np.cosh(2*x*np.sin(a))+np.cos(a))
        acc = -delta*np.sum(den/np.cosh(x/L)**2)/(4*a*128*L)
        theory = analytic(a,L,delta,1/3)[1]
        for tag in (0,8):
            row = rows[f"{case}_{tag}_s128"]
            v = record(row,"speed")
            # Odd part of X' near zero for the static post-switch continuation.
            approx = 64*(8*v[1]-v[2])/6
            raw = row["initial_rate"]
            release[f"{case}_{tag}"] = dict(raw=raw,expected=math.cos(a),quadrature=theory,
                acceleration=float(acc),velocity_stencil=float(approx),
                second_difference=float(2*record(row,"X")[1]*64**2))
            if abs(raw-math.cos(a))>1.e-8 or abs(acc-theory)>1.e-8:
                flags.append(f"{case}_{tag} initial data")
    family = {}
    for obs in EPS:
        data = np.stack([record(rows[f"primary_{i}_s128"],obs) for i in range(9)])
        diff = max(float(np.max(abs(data-np.stack([record(rows[f"primary_{i}_{g}"],obs)
                           for i in range(9)])))) for g in ("s64","b128"))
        rad = 4*diff+FLOOR
        levels = {}
        for mul in (.1,1.,10.,100.):
            eps = mul*EPS[obs]
            # Each sampled vertex may shift independently by rad in the max norm.
            levels[str(mul)] = dict(lower=cover(data,eps+rad),nominal=cover(data,eps),
                                    upper=cover(data,eps-rad) if eps>rad else 9)
        family[obs]=dict(levels=levels,radius=rad,span=float(np.max(np.ptp(data,axis=0))))
    return dict(panels=out,symmetry=symmetric,release=release,sampled_family=family)


def main():
    recipe = AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid = dict(part=json.loads(recipe.read_bytes())["parameters"]["part"]["choices"])
    sources = {f.name:sha(f) for f in [recipe, *[AREA/k for k in (
        "forecast.md","public_push.json","clock-forecast.md","public_clock_push.json",
        "matched.py","test_matched.py","blind_fd.py","test_blind_fd.py")]]}
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except (FloatingPointError,ArithmeticError,ValueError) as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row else "diagnostic")
        return
    jobs,inputs = collect(RECIPE,grid,lambda v:v["sources"]==sources)
    rows = {k:jobs[k,]["row"] for k in grid["part"]}
    flags = [k for k,v in rows.items() if "lost" in v]
    summary = {} if flags else reduce(rows,flags)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("matched","blind_fd")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
        failures=[str(v[0]) for v in tests.failures+tests.errors],**summary))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
