"""Paired velocity tests at fixed launch positions. See offset-field.md."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
import compact_field as field
from chromatic import check, score, controls

REF = field.ROWS[14.]
FAST = [14+i/128 for i in (67,91,117)]
OFFSETS = [0.,.25,.5,.75,.92,1.,1.3,1.6,2.,REF["shift"],-1.,-2.]
START = REF["shift"]-np.array(OFFSETS)
TIMES = np.arange(400,4801,16)
TRIALS = [f"{i}-{k}" for i in range(21) for k in range(4 if i<6 else 3)]
OBS = np.array([REF["b"]*t+START for t in TIMES])
VIEWS = {"history":slice(None),"alternate":slice(None,None,2),"snapshot":slice(-1,None)}
EPS = (1,2,4)  # twice the permitted error in percentage points


def profile(j,common):
    p = field.ROWS[j]
    q = REF if common else p
    y = (p["b"]-REF["b"])*TIMES[:,None]+q["shift"]-START
    def f(x):
        return np.arctan(np.tan(q["a"]/2)*np.tanh(q["kappa"]*x))
    return (5/3)*(f(y+12)-f(y-12))


def select():
    check(np.all(np.abs(OBS)<=.11*TIMES[:,None]),"causal reports")
    check(all(14<j<=15 and j not in field.PANEL for j in FAST),"fast phases")
    slow = [14-i/128 for i in range(1,129) if 14-i/128 not in field.PANEL]
    check(all(field.ROWS[j]["b"]<REF["b"] for j in slow),"slow direction")
    check(all(field.ROWS[j]["b"]>REF["b"] for j in FAST),"fast direction")
    labels,chosen = FAST.copy(),[]
    forecasts = {j:profile(j,False) for j in slow+FAST}
    for z in (0.,1.3,.5,2.,1.,1.6):
        w = OFFSETS.index(z)
        for i,j in enumerate(FAST):
            gap,r = min((float(np.max(abs(forecasts[j][:,w]-forecasts[r][:,w]))),r)
                        for r in slow)
            chosen.append(dict(fast=i,slow=len(labels),index=w,contrast=gap))
            labels.append(r)
            slow.remove(r)
    check(len(set(labels))==21 and not set(labels).intersection(field.PANEL),"held out")
    return labels,chosen


def contrasts(values):
    return np.max(abs(values[:3,None,:,:]-values[None,3:,:,:]),axis=2)


def decisions(contrast,width):
    # For display only. Compute exact threshold comparisons from samples in audit.
    return (contrast>width/100).tolist()


def edges(values,width):
    def split(f,s):
        low,high = sorted((float(f),float(s)))
        a,b = high.as_integer_ratio()
        c,d = low.as_integer_ratio()
        return 100*(a*d-b*c)>width*b*d
    def edge(i,j,w):
        gaps = abs(values[i,:,w]-values[j,:,w])
        peak = float(gaps.max())
        if abs(peak-width/100)>1e-14:
            return peak>width/100
        return any(split(values[i,t,w],values[j,t,w]) for t in range(len(TIMES)))
    return np.array([[[edge(i,j,w) for w in range(len(OFFSETS))]
                      for j in range(3,21)] for i in range(3)])


def labels(values,previous=None):
    rows = []
    for mode,times in VIEWS.items():
        for w,z in enumerate(OFFSETS):
            for width in EPS:
                val = values[:,times,w].tolist()
                alt = None if previous is None else previous[:,times,w].tolist()
                result = score(val,width,alt)
                rows.append(dict(mode=mode,z=z,width=width,**result))
    return rows


def predictions(phases):
    return {key:np.array([profile(j,common) for j in phases])
            for key,common in (("full",False),("common",True))}


def frozen(phases,chosen):
    result = dict(phases=phases,selected=chosen,offsets=OFFSETS,start=START.tolist(),
                  times=TIMES.tolist(),speed=REF["b"],levels=field.MESH)
    for name,y in predictions(phases).items():
        result[name] = dict(contrast=contrasts(y).tolist(),labels=labels(y),
                            incompatible=edges(y,2).tolist())
    return result


def read(x,u,v,n,sites):
    # The origin for cumulative Simpson stays on an even index.
    a = max(0,int(np.searchsorted(x,min(sites)-24))//2*2)
    b = min(len(x),int(np.searchsorted(x,max(sites)+24))//2*2+1)
    den = abs(u[a:b])**2+abs(v[a:b])**2
    tail = cumulative_simpson(den,dx=1/n,initial=0)
    curve = CubicSpline(x[a:b],tail)
    return (curve(sites+12)-curve(sites-12))/2.4


def control():
    controls()
    results = []
    for j,k in zip(FAST,(0,1,2)):
        n,m = field.MESH[k]
        x = field.grid(32,n)
        z = field.initial(x,n,j)
        a,b = field.full(z,z,n,1/m,16*m)
        u = field.propagate(z,n,1/m,16*m)
        v = field.mirror(u)
        sites = REF["b"]*16+START
        integral = cumulative_simpson(abs(a)**2+abs(b)**2,dx=1/n,initial=0)
        ref = CubicSpline(x,integral)
        errors = [float(abs(a-u).max()),float(abs(b-v).max()),
                  float(abs(read(x,u,v,n,sites)-(ref(sites+12)-ref(sites-12))/2.4).max())]
        check(max(errors)<1e-9,("short control",j,errors))
        results.append(errors)
    return results


def propagate(j,level):
    n,m = field.MESH[level]
    now,u = 0,None
    records = dict(linear=[],thirring=[])
    quality = []
    for stop in (400,800,1600,3200,4800):
        x = field.grid(stop,n)
        z = field.initial(x,n,j)
        u = z if u is None else np.pad(u,(len(z)-len(u))//2)
        for it in np.flatnonzero((TIMES>now)&(TIMES<=stop)):
            t = int(TIMES[it])
            u = field.propagate(u,n,1/m,(t-now)*m)
            now = t
            states = {"linear":field.linear(z,z,field.factors(len(z),n,t)),
                      "thirring":(u,field.mirror(u))}
            for name,(a,b) in states.items():
                values = read(x,a,b,n,OBS[it])
                check(np.all(np.isfinite(values)),"nonfinite charge")
                records[name].append(values.tolist())
                if t==stop:
                    den = abs(a)**2+abs(b)**2
                    quality.append(dict(time=t,law=name,charge=float(den.sum()/n-2.4),
                        edge=float(den[abs(x)>t+32].sum()/n),
                        symmetry=float(abs(a-field.mirror(b)).max())))
        check(now==stop,"missing endpoint")
    return dict(j=j,level=level,records=records,quality=quality)


def compare(phases,chosen,rows):
    check(set(rows)==set(TRIALS),"trial roster")
    flags = []
    for trial,row in rows.items():
        i,k = map(int,trial.split("-"))
        check((row["j"],row["level"])==(phases[i],k) and len(row["quality"])==10,"record")
        for r in row["quality"]:
            if abs(r["charge"])>1e-7 or r["edge"]>1e-6 or r["symmetry"]>1e-8:
                flags.append([trial,r])
    result = dict(flags=flags,phases=phases)
    shape = (21,len(TIMES),len(OFFSETS))
    for law in ("linear","thirring"):
        def get(level,n):
            return np.array([rows[f"{i}-{level}"]["records"][law] for i in range(n)])
        a,b,c = [get(k,21) for k in range(3)]
        d = get(3,6)
        check(a.shape==b.shape==c.shape==shape,"sample shape")
        def step(p,q):
            return float(abs(p-q).max())
        C = contrasts(c)
        actual = edges(c,2)
        mins = C.min(axis=(0,1))
        item = dict(medium_step=step(a,b),fine_step=step(b,c),time_step=step(b[:6],d),
                    space_step=step(d,c[:6]),minimum=mins.tolist(),closer=bool(mins[0]<mins[9]),
                    labels=[labels(a),labels(b),labels(c,b)],contrast=C.tolist(),
                    incompatible=actual.tolist())
        if law=="thirring":
            for name,y in predictions(phases).items():
                E = edges(y,2)
                chosen_gaps = []
                for r in chosen:
                    key = (r["fast"],r["slow"]-3,r["index"])
                    chosen_gaps.append(dict(**r,actual=float(C[key]),prediction=float(contrasts(y)[key]),
                                            missed=bool(actual[key]!=E[key])))
                item[name] = dict(max_error=step(y,c),signed=(C-contrasts(y)).tolist(),
                    false_positive=np.argwhere(E&~actual).tolist(),false_negative=np.argwhere(~E&actual).tolist(),
                    mismatches=int(np.sum(E!=actual)),chosen=chosen_gaps)
            item["full_improves"] = {key:item["full"][key]<item["common"][key]
                                     for key in ("max_error","mismatches")}
        result[law] = item
    return result
