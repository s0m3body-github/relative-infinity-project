"""Targeted finite-time aperture residuals. Use both channel amplitudes."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
import compact_field as m
import offset_field as launch
from chromatic import check
from padding import embed, regression

HERE = Path(__file__).parent
TABLE = json.loads((HERE/"data/launch-forecast.json").read_bytes())["table"]
PHASES = TABLE["phases"]
# Trial indices are absolute, including the three fast inputs.
MISSES = [(0,6,6),(1,12,3),(2,17,4),(2,19,3)]
CONTROLS = [(0,3,0),(0,3,9)]
SITES = sorted({w for i,j,w in MISSES+CONTROLS})
INPUTS = sorted({p for i,j,w in MISSES+CONTROLS for p in (i,j)})
TIMES = np.arange(3200,5441)/2.
SETTINGS = [(6,12,"split"),(6,16,"split"),(8,16,"split"),(8,24,"split"),
            (12,24,"split"),(8,16,"left"),(8,16,"full")]
CASES = [(i,k) for k in range(len(SETTINGS)) for i in (INPUTS if k!=6 else [2,19])]
Z = np.array(launch.OFFSETS)[SITES]
X0 = launch.START[SITES]


def record(x,n,u,v,t,r):
    sites = launch.REF["b"]*t+X0
    a = int(np.searchsorted(x,min(sites)-24))//2*2
    b = int(np.searchsorted(x,max(sites)+24))//2*2+1
    check(a>=0 and b<=len(x) and np.max(abs(sites))+t+12<=1.11*t+12,"aperture")
    xx = x[a:b]
    field = np.array([u[a:b],v[a:b]])
    sol = m.wave(xx,t,r)
    err = field-sol
    # Same quadrature and interpolation on all terms. No shift or phase fit.
    density = np.array([(abs(field)**2).sum(axis=0),(abs(sol)**2).sum(axis=0),
                        2*(sol.conj()*err).real.sum(axis=0),(abs(err)**2).sum(axis=0)])
    cs = CubicSpline(xx,cumulative_simpson(density,dx=1/n,axis=1,initial=0),axis=1)
    raw = (cs(sites+12)-cs(sites-12))/2.4
    y = r["b"]*t+r["shift"]-sites
    def f(d):
        return np.arctan(np.tan(r["a"]/2)*np.tanh(r["kappa"]*d))
    model = (5/3)*(f(y+12)-f(y-12))
    check(np.isfinite(raw).all() and np.max(abs(raw[0]-raw[1:].sum(axis=0)))<1e-11,"closure")
    return np.vstack([raw,model])


def controls():
    regression()
    x = m.grid(400,8)
    r = m.ROWS[14.]
    wave = m.wave(x,400,r)
    for factor in (1,1j,-1,.5):
        a,b,c,d,p = record(x,8,*(wave*factor),400,r)
        check(np.max(abs(a-b*abs(factor)**2))<1e-12 and
              np.max(abs(c-b*2*(factor-1).real))<1e-12 and
              np.max(abs(d-b*abs(factor-1)**2))<1e-12 and
              np.max(abs(b-p))<1e-6,"solitary control")
    check(len(CASES)==50 and len(set(CASES))==50,"controls")
    return dict(cases=CASES,settings=SETTINGS,pairs=MISSES,controls=CONTROLS,offsets=Z.tolist())


def run(part):
    i,k = CASES[part]
    n,mult,mode = SETTINGS[k]
    j = PHASES[i]
    r = m.ROWS[j]
    samples,guards = [],[]
    now = 0
    for stop in (400,800,1600,3200):
        x = m.grid(stop,n)
        if not now:
            u = m.initial(x,n,j)
            v = u.copy()
        else:
            width = (len(x)-len(u))//2
            u = embed(u,width,"left" if mode=="left" else "split")
            if mode=="full":
                v = embed(v,width,"split")
        ticks = [stop*mult] if stop<=1600 else range(1600*mult+mult//2,2720*mult+1,mult//2)
        for tick in ticks:
            if mode=="full":
                u,v = m.full(u,v,n,1/mult,tick-now)
            else:
                u = m.propagate(u,n,1/mult,tick-now)
                v = m.mirror(u)
            now = tick
            t = now/mult
            if t>=1600:
                samples.append(record(x,n,u,v,t,r))
            if t==min(stop,2720):
                den = abs(u)**2+abs(v)**2
                guards.append(dict(t=t,charge=float(den.sum()/n-2.4),
                        edge=float(den[abs(x)>t+32].sum()/n),
                        symmetry=float(abs(u-m.mirror(v)).max())))
    values = np.array(samples)
    check(values.shape==(len(TIMES),5,len(SITES)),"sample roster")
    return dict(index=i,phase=j,setting=k,guards=guards,samples=values.tolist())


def compare(rows):
    import gzip
    archive = json.loads(gzip.decompress((HERE/"data/launch-readings.json.gz").read_bytes()))
    old_t = np.flatnonzero((launch.TIMES>=1600)&(launch.TIMES<=2720))
    check(np.array_equal(launch.TIMES[old_t],TIMES[::32]),"original schedule")
    data,flags,changes = {},[],[]
    for p,r in enumerate(rows):
        i,k = CASES[p]
        check((i,k,PHASES[i])==(r["index"],r["setting"],r["phase"]),"input")
        a = data[i,k] = np.asarray(r["samples"])
        check(a.shape==(len(TIMES),5,len(SITES)) and np.isfinite(a).all(),"values")
        check([q["t"] for q in r["guards"]]==[400,800,1600,2720],"times")
        for q in r["guards"]:
            if abs(q["charge"])>1e-7 or q["edge"]>1e-6 or q["symmetry"]>1e-8:
                flags.append([i,k,q])
        if k in (0,1,2,5,6):
            level = {0:1,1:3}.get(k,2)
            tag = f"{i}-{level}"
            if tag in archive:
                ref = np.array(archive[tag]["records"]["thirring"])[old_t][:,SITES]
                changes.append(dict(i=i,k=k,trial=tag,change=float(abs(ref-a[::32,0]).max())))
    findings = []
    for i,j,w in MISSES+CONTROLS:
        for k in range(len(SETTINGS)):
            if (i,k) not in data or (j,k) not in data:
                continue
            d = (data[i,k]-data[j,k])[:,:,SITES.index(w)]
            y,s,c,e,p = d.T
            h = int(abs(y).argmax())
            g = int(abs(y[::32]).argmax())*32
            at = np.flatnonzero(abs(y)>.02)
            max_gap = lambda a: float(abs(a).max())
            if min(abs(max_gap(y)-.02),abs(max_gap(y[::32])-.02))<1e-12:
                flags.append([i,j,k,"rounding"])
            findings.append(dict(pair=[i,j],z=launch.OFFSETS[w],setting=k,peak=float(TIMES[h]),
                signed=d[h].tolist(),restricted=float(TIMES[g]),restricted_signed=d[g].tolist(),
                excess_samples=len(at),first=float(TIMES[at[0]]) if len(at) else None,
                full=max_gap(y),old=max_gap(y[::32]),half_rate=max_gap(y[::2]),model=max_gap(p),
                no_interference=max_gap(s+e),no_square=max_gap(s+c),
                quad=max_gap(s-p),closure=max_gap(y-s-c-e)))
    return dict(flags=flags,settings=SETTINGS,controls=CONTROLS,changes=changes,findings=findings)
