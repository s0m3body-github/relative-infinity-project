"""An autonomous reciprocal scalar and two clocks released from a common displacement."""
from math import cos,sin,exp,log,pi
import numpy as np
from numba import njit
from rip_queue.data import sha
from . import scheduled, log_dressing as d, carrier as c, clock_paths as q

OFFSET = log(.9)


def prepare(pair,s,law,n,kind):
    angles = d.TYPES[pair]
    alpha = d.ALPHA/s**dict(A=0,B=1,C=2,none=0)[law] if law!="none" else 0.
    w = d.MU/(s*np.sqrt(2.))
    b = 0. if kind=="quiet" else OFFSET
    x = np.arange(-24*s*n,24*s*n)/n
    if kind=="plain" or not alpha:
        f = np.full_like(x,b)
        z = np.stack([c.profile(np.clip(x,-280,280),a,exp(b),1.) for a in angles])
    else:
        grid,y,h,*_ = d.profile(angles,s,alpha,b,176,48)
        t = 2*np.log1p(abs(x)/4)/np.log1p(grid.H/4)-1
        def read(arr):
            coeff = np.fft.rfft(np.r_[arr[::-1],arr[1:-1]]).real/(len(arr)-1)
            coeff[[0,-1]] *= .5
            return np.polynomial.chebyshev.chebval(t,coeff)
        A,B,_ = grid.split(y)
        u = np.stack([read(a)+1j*np.sign(x)*read(v) for a,v in zip(A,B)])
        z = np.stack((u,u.conj()),axis=1)
        f = b+read(h)
    return z,f,np.zeros_like(f),alpha/2,w


@njit
def update(z,f,v,n,g,w,count):
    direction = 1 if count>0 else -1
    dt = direction/n
    b = dt/2
    N = len(f)
    tmp = np.empty_like(z)
    for _ in range(abs(count)):
        for side in range(2):
            for i in range(N):
                r = i+direction
                l = i-direction
                if r==N:
                    r = 0
                if l==N:
                    l = 0
                mass = exp(f[i])
                a = b*mass
                co,si = cos(a),complex(0.,-sin(a))
                force = .5*n*n*(f[r]+f[l]-2*f[i])-w*w*f[i]
                for j in range(2):
                    if side==0:
                        u,p,_x = c.phase(z[j,0,i],z[j,1,i],b)
                        u,p,mix = c.change(u,p,co,si)
                        tmp[j,0,r],tmp[j,1,l] = u,p
                    else:
                        u,p,mix = c.change(tmp[j,0,i],tmp[j,1,i],co,si)
                        u,p,_x = c.phase(u,p,b)
                        z[j,0,i],z[j,1,i] = u,p
                    force -= g*mass*mix
                v[i] += b*force
            if side==0:
                for i in range(N):
                    f[i] += dt*v[i]


def energy(z,f,v,n,g,w):
    if not g:
        raise ValueError("one-way control has no combined energy")
    field = (v*v+.5*(n*(f-np.roll(f,1)))**2+(w*f)**2)/(2*g)
    return float((field.sum()+sum(c.motion.fields(u,1/n,0.,np.exp(f),1.)["E"].sum() for u in z))/n)


def measure(phase,t,s):
    ticks = phase[0]/(2*pi*s)
    if ticks[-1]<16 or np.min(np.diff(ticks))<=0:
        raise ArithmeticError("short clock")
    send = np.interp(np.arange(17),ticks,t)
    if send[4]+96*s>t[-1]:
        raise ArithmeticError("short radar")
    ratio = np.diff(np.interp(send,t,phase[1]))/(2*pi*s)
    y = (ratio/ratio[0]-1)*1.e6
    arrival = np.interp(send[:2]+48*s,t,ticks)
    mid = np.interp(.5,ticks,t)
    rate = np.gradient(ticks,t,edge_order=2)
    echo = (np.interp(send[[0,2,4]]+96*s,t,ticks)-np.array([0,2,4]))/2
    return dict(ppm=y.tolist(),rms=float(np.mean(y*y)**.5),ratio=float(ratio[0]),
        line=float(np.interp(mid+48*s,t,rate)/np.interp(mid,t,rate)-1),
        interval=float(arrival[1]-arrival[0]-1),growth=float(echo[-1]/echo[0]-1),
        curvature=float((echo[2]-2*echo[1]+echo[0])/(4*echo[1])),radar=echo.tolist())


def trial(key):
    pair,law,kind,x,num = key.split("_")
    s,n = int(x),int(num)
    z,f,v,g,w = prepare(pair,s,law,n,kind)
    center = len(f)//2
    target = np.sum(abs(z)**2,axis=(1,2))/n
    charge = tail = change = 0.
    record,macro = [],[]
    E = energy(z,f,v,n,g,w) if g else None
    for i in range(640*s+1):
        if i:
            update(z,f,v,n,g,w,n//4)
        record.append(z[:,:,center].sum(axis=1))
        if i%(16*s)==0:
            rho = np.sum(abs(z)**2,axis=1)
            charge = max(charge,float(max(abs(rho.sum(axis=1)/n-target))))
            tail = max(tail,float((rho[:,:center//3].sum()+rho[:,-(center//3):].sum())/n))
            if g:
                change = max(change,abs(energy(z,f,v,n,g,w)/E-1))
            mean = float(f.mean())
            free = (0. if kind=="quiet" else OFFSET)*cos(w*i/4)
            macro.append([i/(4*s),mean,mean-free,float(f[center])])
    phase = q.phase_trace(record)
    t = np.arange(len(record))/4
    a,b = measure(phase,t,s),measure(phase[:,::2],t[::2],s)
    return dict(**a,macro=macro,charge=charge,tail=tail,energy=E,energy_change=change if g else None,
           sampling=float(np.max(abs(np.array(a["ppm"])-b["ppm"]))),initial=target.tolist())


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        if v["charge"]>1.e-8 or v["tail"]>.01 or (v["energy_change"] or 0.)>.01:
            flags.append(key+" monitor")
        label,n = key.rsplit("_",1)
        panels.setdefault(label,{})[n] = v
    out = {}
    for label,tab in panels.items():
        if not all(str(n) in tab for n in (12,24,48)):
            flags.append(label+" incomplete")
            continue
        seq = [tab[str(n)] for n in (12,24,48)]
        block = out[label] = {}
        for k in ("ppm","line","interval","growth","curvature","macro"):
            a,b,c0 = (np.asarray(row[k]) for row in seq)
            prev,limit = (4*b-a)/3,(4*c0-b)/3
            block[k] = dict(limit=limit.tolist(),change=float(abs(c0-b).max()),
                            gap=float(abs(limit-prev).max()))
            if k=="ppm":
                block["rms"] = float(np.mean(limit*limit)**.5)
                block["rms_gap"] = float(np.mean((limit-prev)**2)**.5)
                block["raw_rms"] = [v["rms"] for v in seq]
        block["max_source_effect"] = float(np.max(abs(np.asarray(block["macro"]["limit"])[:,2])))
        block["sampling"] = seq[-1]["sampling"]
    for key,x in out.items():
        pair,law,kind,num = key.split("_")
        ctrl = out.get(f"{pair}_none_ready_{num}")
        if ctrl:
            x["growth_change"] = x["growth"]["limit"]-ctrl["growth"]["limit"]
        quiet = out.get(f"{pair}_{law}_quiet_{num}")
        if quiet:
            x["quiet_rms"] = quiet["rms"]
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("log-release","log_release",
        {k:sha(scheduled.AREA/k) for k in ("scale_forecast.md","log_dressing.py","log_dressing.md",
                                         "carrier.py","clock_paths.py","cancellation.py")},trial,reduce)
