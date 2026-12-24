"""Signed matter-only and interaction contrasts with a true stationary control."""
from . import scheduled,zero_mean as z
from .zero_mean import c,d
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid
from rip_queue.data import sha
import json

CASES = ("A","B","C","D","rest")
MEAN = scheduled.AREA/"signed_residual_results.json"


def equilibrium(pair,L,n,speed):
    angles = np.array(z.TYPES[pair])
    size = len(angles)
    H = L/2
    x = np.arange(L*4+1)/8
    u = np.stack([c.profile(x-H if pair=="far" and i==2 else x,a,1.,1.)[0]
                  for i,a in enumerate(angles)])
    guess = np.vstack((u.real,u.imag,cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.),
                       np.zeros((2,len(x)))))
    def rhs(x,y,w):
        A,B = y[:size],y[size:2*size]
        D = A*A+B*B
        mass = np.exp(y[-2])
        source = 2*mass*(A*A-B*B).sum(axis=0)
        return np.vstack((-B*(mass+D+w[:,None]),-A*(mass-D-w[:,None]),D,
                          y[-1],d.MU**2*y[-2]+d.ALPHA*source))
    def boundary(a,b,w):
        return np.r_[a[size:2*size],b[size:2*size],a[2*size:-2],b[2*size:-2]-angles,a[-1],b[-1]]
    res = solve_bvp(rhs,boundary,x,guess,p=np.cos(angles),tol=2.e-10,max_nodes=30000)
    if not res.success or min(res.p)<=0:
        raise ArithmeticError(res.message)
    x = np.arange(-L*n//2,L*n//2)/n
    y = res.sol(abs(x))
    u = y[:size]+1j*y[size:2*size]*np.sign(x)
    c2 = z.SPEED[speed]
    return np.stack((u,u.conj()),axis=1),y[-2].copy(),np.zeros_like(x),c2*d.ALPHA,np.sqrt(c2)*d.MU,c2


def measure(phase,t,L):
    ticks = phase[0]/(2*np.pi)
    sends = np.interp(np.arange(17),ticks,t)
    if sends[12]+2*L>t[-1] or ticks[-1]<16:
        raise ArithmeticError("missing observation stages")
    r = np.diff(np.interp(sends,t,phase[1]))/(2*np.pi)
    y = 1.e6*(r/r[0]-1)
    rate = np.gradient(ticks,t,edge_order=2)
    mid = np.interp(.5,ticks,t)
    radar = (np.interp(sends[:13]+2*L,t,ticks)-np.arange(13))/2
    return dict(line=float(np.interp(mid+L,t,rate)/np.interp(mid,t,rate)-1),
        interval=float(np.diff(np.interp(sends[:2]+L,t,ticks))[0]-1),ppm=y.tolist(),
        radar=radar.tolist(),growth=float(radar[4]/radar[0]-1),late=float(radar[12]/radar[8]-1),
        curvature=float((radar[4]+radar[0]-2*radar[2])/(4*radar[2])))


def energy(u,h,p,g,w,c2,n):
    F = np.exp(h)
    matter = sum(c.motion.fields(wave,1/n,0.,F,1.)["E"].sum()/n for wave in u)
    return float(matter+np.sum(p*p+c2*(n*(h-np.roll(h,1)))**2+(w*h)**2)/(2*g*n))


def trial(key):
    speed,pair,l,num,k = key.split("_")
    L,n = int(l),int(num)
    u,h,p,g,w,c2 = (equilibrium(pair,L,n,speed) if k=="rest" else z.prepare(pair,k,L,n,speed))
    T = 2*L+144
    E = energy(u,h,p,g,w,c2,n) if g else None
    target = np.sum(abs(u)**2,axis=(1,2))/n
    drift = charge = 0.
    records,means = [],[]
    for i in range(8*T+1):
        if i:
            z.update(u,h,p,n,g,w,c2,n//8)
        records.append(u[:2,:,len(h)//2].sum(axis=1))
        if i%32==0:
            charge = max(charge,float(max(abs(np.sum(abs(u)**2,axis=(1,2))/n-target))))
            if g:
                drift = max(drift,abs(energy(u,h,p,g,w,c2,n)/E-1))
            means.append(float(h.mean()))
    t = np.arange(len(records))/8
    phase = z.r.q.phase_trace(records)
    a = measure(phase,t,L)
    b = measure(phase[:,::2],t[::2],L)
    a["mean"] = (np.asarray(means)-means[0]).tolist()
    b["mean"] = a["mean"]
    return dict(primary=a,coarse=b,charge=charge,energy=drift if g else None,
                initial=target.tolist(),mean0=means[0])


def factor(x):
    a,b,c0,d0 = x
    return dict(matter=b-a,interaction=d0-c0-b+a,background=c0-a)


def reduce(rows,flags):
    out = {}
    if json.loads(MEAN.read_bytes())["flags"]:
        flags.append("initial sign check")
    for key,v in rows.items():
        if "lost" not in v and (v["charge"]>1.e-8 or (v["energy"] or 0.)>.01):
            flags.append(key+" monitor")
    groups = sorted(set(k.rsplit("_",2)[0] for k in rows))
    for label in groups:
        speed,pair,L = label.split("_")
        def key(n,k):
            # A and C depend only on the two clock angles.
            typ = "AB" if pair in ("centre","far") and k in ("A","C") else pair
            return f"{speed}_{typ}_{L}_{n}_{k}"
        if any("primary" not in rows.get(key(n,k),{}) for k in CASES for n in (24,48,96)):
            flags.append(label+" incomplete")
            continue
        def values(n,what,tag="primary"):
            x = [np.array(rows[key(n,k)][tag][what]) for k in CASES]
            return {**dict(zip(CASES,x)),**factor(x[:4])}
        panel = out[label] = {}
        for what in values_of_interest:
            a,b,c0 = (values(n,what) for n in (24,48,96))
            alt = values(96,what,"coarse")
            for kind in a:
                low = (4*b[kind]-a[kind])/3
                limit = (4*c0[kind]-b[kind])/3
                row = dict(limit=limit.tolist(),mesh=float(np.max(abs(c0[kind]-b[kind]))),
                    extrapolation=float(np.max(abs(limit-low))),sampling=float(np.max(abs(c0[kind]-alt[kind]))))
                if what=="ppm":
                    row.update(rms=float(np.mean(limit*limit)**.5),gap=float(np.mean((limit-low)**2)**.5))
                panel.setdefault(kind,{})[what] = row
    return dict(series=out)


values_of_interest = ("line","interval","growth","late","curvature","radar","ppm","mean")
if __name__=="__main__":
    scheduled.study("zero-echo","zero_echo",{"sign":sha(MEAN),
        **{k:sha(scheduled.AREA/k) for k in ("zero_mean.py","log_release.py","log_dressing.py",
                                         "carrier.py","common_scale_forecast.md")}},trial,reduce)
