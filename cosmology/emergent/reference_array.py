"""Passive and weak reciprocal reference stations on the same initial physical ring."""
from math import cos,sin,exp
import numpy as np
from numba import njit
from scipy.integrate import cumulative_trapezoid
from rip_queue.data import sha
from . import scheduled, turn_pairs as p, carrier as c

e = p.e
ANGLES = dict(A=.60,B=.85,C=1.2987749538375275)
CASES = dict(light=("AB",20,.01,"light"),off=("AB",20,.01,"off"),
             rest=("AA",20,0.,"static"),moving=("AA",20,.015,"static"),
             wide=("AA",22,.005,"static"))
TIMES = (0,144,288,432,576)


# Specialize the two-port step in field_fall.py for N action weights.
@njit
def weighted(z,h,v,n,count,mu2,alpha,nu2,kap,P,weights,rolling=False,rising=False):
    N = h.shape[1]
    direction = 1 if count>0 else -1
    half = .5*direction/n
    tmp = np.empty_like(z)
    for _ in range(abs(count)):
        for side in range(2):
            for i in range(N):
                rgt = i+direction
                if rgt==N:
                    rgt = 0
                left = i-direction
                if left==N:
                    left = 0
                m = exp(h[0,i]+h[1,i])
                co,si = cos(half*m),complex(0.,-sin(half*m))
                mix = 0.
                for j in range(z.shape[0]):
                    if side==0:
                        a,b,_x = c.phase(z[j,0,i],z[j,1,i],half)
                        a,b,rho = c.change(a,b,co,si)
                        tmp[j,0,rgt],tmp[j,1,left] = a,b
                    else:
                        a,b,rho = c.change(tmp[j,0,i],tmp[j,1,i],co,si)
                        a,b,_x = c.phase(a,b,half)
                        z[j,0,i],z[j,1,i] = a,b
                    mix += rho*weights[j]
                v[0,i] -= half*alpha*m*mix
                v[1,i] -= half*kap*m*mix
            if side==0:
                for stage in range(3):
                    dt = half if stage==1 else half/2
                    for i in range(N):
                        j = i+1 if i+1<N else 0
                        a,b = h[0,i],h[1,i]
                        V = mu2*exp(P*b)
                        v[0,i] += dt*(n*n*(h[0,i-1]+h[0,j]-2*a)-V*a)
                        drive = nu2*exp(-2*b) if rolling else -nu2*b
                        if rising:
                            drive = -nu2*exp(2*b)
                        v[1,i] += dt*(n*n*(h[1,i-1]+h[1,j]-2*b)+drive-kap*.5*P*V*a*a/alpha)
                    if stage<2:
                        for i in range(N):
                            h[0,i] += half*v[0,i]
                            h[1,i] += half*v[1,i]


def evolve(a,n,steps,w):
    weighted(a.z,a.h,a.v,n,steps,e.q.MU**2,e.q.ALPHA,a.nu**2,a.kap,2,w,True)


def prepare(case,L,n,angle,weight):
    pair,d,v,mode = CASES[case]
    a,_ = e.launch(pair,d,L,n,v,mode)
    x = e.grid(L,n)
    sites = (np.arange(8)+.5)*L/8-L/2
    probes = []
    for y in sites:
        u = (x-y+L/2)%L-L/2
        scale = np.exp(a.h[:,len(x)//2+int(n*y)].sum())
        probes.append(c.profile(u,angle,scale,1.))
    a.z = np.concatenate((a.z,np.array(probes)),axis=0)
    return a,np.r_[1.,1.,np.full(8,weight)],sites


def record(t,x,tau):
    return dict(t=t,x=x,tau=tau)


def sample(d,t,key="tau"):
    if not len(d["t"]) or t<0 or t>d["t"][-1]:
        raise ArithmeticError("missing station")
    return float(np.interp(t,d["t"],d[key]))


def links(clocks,j,s,L):
    me = clocks[j]
    def event(a,b,t,sign,offset):
        x = sample(a,t,"x")
        target = t-sign*x+offset
        w = b["t"]-sign*b["x"]
        if not len(w) or target>w[-1] or target<w[0]:
            raise ArithmeticError("receiver")
        return float(np.interp(target,w,b["t"]))
    def lap(u,sign):
        return event(me,me,u,sign,L)
    def reflect(u,sign,k):
        other = clocks[(j+sign*k)%8]
        shift = ((j+sign*k)//8)*L*sign
        gap = sign*(sample(other,u,"x")-sample(me,u,"x"))+shift
        if not 0<gap<L:
            raise ArithmeticError("changed image")
        mid = event(me,other,u,sign,shift)
        return mid,event(other,me,mid,-sign,shift)
    out = {}
    try:
        initial = sample(me,s)
    except ArithmeticError:
        return out
    for sign,name in ((1,"plus"),(-1,"minus")):
        try:
            u = lap(s,sign)
            out[name] = sample(me,u)-initial
            out[name+"_end"]=u
        except ArithmeticError:
            pass
    for sign,k,name in ((1,1,"right"),(-1,1,"left"),(1,4,"opposite"),(-1,4,"other")):
        try:
            mid,u = reflect(s,sign,k)
            out[name] = sample(me,u)-initial
        except ArithmeticError:
            pass
    try:
        mid,u = reflect(s,1,1)
        other = clocks[(j+1)%8]
        mid2,_ = reflect(s+1,1,1)
        out["frequency"]=(sample(me,s+1)-initial)/(sample(other,mid2)-sample(other,mid))
        out["crossed"]=sample(me,lap(u,-1))-sample(me,reflect(lap(s,1),1,1)[1])
    except ArithmeticError:
        pass
    return out


def energy(a,n,w):
    h,b = a.h
    r,s = a.v
    hp,bp = c.motion.derivative(a.h,1/n)
    m = np.exp(h+b)
    y = sum(k*c.motion.fields(z,1/n,0.,m)["E"] for k,z in zip(w,a.z) if k)
    y += .5*(r*r+hp*hp+e.q.MU**2*np.exp(2*b)*h*h)/e.q.ALPHA
    if a.kap:
        y += .5*(s*s+bp*bp+a.nu**2*np.exp(-2*b))/a.kap
    return float(np.sum(y)/n)


def growth(recorded):
    initial = recorded[0]
    panel = {}
    for i,rec in enumerate(recorded):
        g = {}
        for k in ("plus","minus","right","left","opposite","other","rate"):
            if k in initial and k in rec:
                g[k] = rec[k]/initial[k]-1.
        if "plus" in g and "minus" in g:
            g["mean"] = (g["plus"]+g["minus"])/2
            g["split"] = g["plus"]-g["minus"]
        panel[str(TIMES[i])] = g
    return panel


def distance(x,y,L):
    return abs((x-y+L/2)%L-L/2)


def trial(key,*,retain_paths=False):
    case,size,letter,eps,grid = key.split("_")
    angle,L,n = ANGLES[letter],int(size),int(grid)
    a,w,sites = prepare(case,L,n,angle,int(eps)/10000)
    N = a.h.shape[1]
    shift = np.exp(2j*np.pi*e.grid(L,n)/L)
    idx = N//2+(sites*n).astype(int)
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    E = energy(a,n,w) if case!="off" else None
    loss = drift = 0.
    prev = np.r_[0.,float(CASES[case][1]),sites]
    paths = [[] for _ in sites]
    bad = ["horizon"]*8
    fixed,centres = [],[]
    for i in range(4*832+1):
        if i:
            evolve(a,n,n//4,w)
        t = i/4
        rho = np.sum(abs(a.z)**2,axis=1)
        vec = (rho*shift).sum(axis=1)/rho.sum(axis=1)
        pos = np.angle(vec)*L/(2*np.pi)
        pos = prev+(pos-prev+L/2)%L-L/2
        if min(abs(vec[:2]))<.25 or not np.all(np.isfinite(pos)) or max(abs(pos[:2]-prev[:2]))>=.25:
            raise ArithmeticError("pair tracking")
        prev = pos
        centres.append(pos[:2].copy())
        fixed.append(a.h[:,idx].copy())
        if i%64==0:
            loss = max(loss,float(max(abs(rho.sum(axis=1)/n-Q))))
            if E is not None:
                drift = max(drift,abs(energy(a,n,w)/E-1))
        for j,trace in enumerate(paths):
            if bad[j]!="horizon":
                continue
            wave = a.z[j+2]
            mid = int(round(n*pos[j+2]))
            try:
                x = mid/n+e.f.mark(np.roll(wave,-mid,axis=1),n)
            except ArithmeticError:
                bad[j]="root"
                continue
            tap = e.tap(wave,n,x)
            if abs(vec[j+2])<.25 or abs(tap)<1.e-5 or not np.isfinite(tap):
                bad[j]="weak"
                continue
            if trace and abs(trace[-1][1]-x)>=.25:
                bad[j]="speed"
                continue
            index = (N//2+int(round(n*x)))%N
            trace.append((t,x,float(np.angle(tap)),a.h[0,index],a.h[1,index],rho[:2,index].sum()))
    t = np.arange(len(centres))/4
    pair = np.array(centres)
    h,b = np.array(fixed).transpose(1,0,2)
    clocks,aux = [],[]
    for j,path in enumerate(paths):
        rec = np.array(path).reshape((-1,6))
        phase = -np.unwrap(rec[:,2])
        bad_phase = np.flatnonzero((np.diff(phase)<=0)|(np.diff(phase)>=.8*np.pi))
        if len(bad_phase):
            rec,phase = rec[:bad_phase[0]+1],phase[:bad_phase[0]+1]
            bad[j]="phase"
        clocks.append(record(rec[:,0],rec[:,1],phase/np.cos(angle)))
        aux.append(rec)
    out = dict(drift=drift if E else None,loss=loss,invalid=bool(loss>1.e-7 or drift>.01),stations=[])
    if retain_paths:
        return clocks,pair,bad,out
    for j,z in enumerate(clocks):
        readings = []
        rec = aux[j]
        near = np.minimum.accumulate(distance(z["x"][:,None],pair[:len(rec)],L).min(axis=1))
        for s in TIMES:
            link = links(clocks,j,s,L)
            if len(rec)>4*s+4:
                link["rate"] = sample(z,s+1)-sample(z,s)
                link["local"] = rec[4*s,[1,3,4,5]].tolist()
            end = max(link.get("plus_end",0.),link.get("minus_end",0.))
            if end:
                link["clearance"]=float(near[min(len(near)-1,int(np.ceil(4*end)))])
            readings.append(link)
        static = {}
        for name,f in (("b",b[:,j]),("mass",b[:,j]+h[:,j])):
            tau = cumulative_trapezoid(np.exp(f),t,initial=0.)
            lap = np.array([tau[4*(s+L)]-tau[4*s] for s in TIMES])
            static[name]=(lap/lap[0]-1).tolist()
        out["stations"].append(dict(status=bad[j],last=float(rec[-1,0]) if len(rec) else None,
            readings=readings,growth=growth(readings),fixed=static))
    return out


def reduce(rows,flags):
    panels,summary = {},{}
    for k,v in rows.items():
        name,L,a,eps,n = k.split("_")
        if "lost" in v:
            continue
        if v["invalid"]:
            flags.append(k+" accuracy")
        panels.setdefault(name+"_"+L+"_"+eps+"_"+n,{})[a]=v
    for name,panel in panels.items():
        if set(panel)!=set(ANGLES):
            flags.append(name+" incomplete")
            continue
        summary[name] = dict(valid=all(not v["invalid"] for v in panel.values()))
        for s in TIMES[1:]:
            available,far = [],[]
            stats = {}
            for j in range(8):
                site = [panel[a]["stations"][j] for a in ANGLES]
                growths = [x["growth"][str(s)] for x in site]
                if not all("mean" in g for g in growths):
                    continue
                available.append(j)
                if min(x["readings"][TIMES.index(s)]["clearance"] for x in site)>=12:
                    far.append(j)
                stats[j] = dict(lap=[x["mean"] for x in growths],direction=[x["split"] for x in growths],
                              b=[x["fixed"]["b"][TIMES.index(s)] for x in site],
                              mass=[x["fixed"]["mass"][TIMES.index(s)] for x in site])
            rec = dict(all_sites=available,far=far)
            for label,subset in (("all",available),("remote",far)):
                if not subset:
                    continue
                g = np.array([stats[j]["lap"] for j in subset])
                b = np.array([stats[j]["b"] for j in subset])
                u = np.array([stats[j]["mass"] for j in subset])
                rec[label] = dict(low=float(g.min()),high=float(g.max()),median=float(np.median(g)),
                     composition=float(np.ptp(g,axis=1).max()),locations=float(np.ptp(g,axis=0).max()),
                     direction=float(np.max(abs(np.array([stats[j]["direction"] for j in subset])))),
                     b_median=float(np.median(b)),mass_median=float(np.median(u)),
                     departure=float(np.max(abs(g-b))))
            summary[name][str(s)] = rec
    return dict(panels=summary)


if __name__=="__main__":
    scheduled.study("reference-array","reference_array",{k:sha(scheduled.AREA/k) for k in (
        "turning_forecast.md","ring_escape.py","turn_pairs.py","turn_archive.py","binding_order.py",
        "carrier.py","passage.py","background_binding.py","signal_order.py","field_fall.py",
        "scale_release.py","second_scale.py","return_span.py")},trial,reduce)
