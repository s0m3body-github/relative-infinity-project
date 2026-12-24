"""Autonomous release, cut momentum, two independent trajectories and a relay."""
from . import scheduled, second_scale as ss, carrier as c
from math import sin,cos,exp
from numba import njit
from scipy.integrate import cumulative_trapezoid, trapezoid
from rip_queue.data import sha
import numpy as np


def prepare(typ,version,L,ratio,n,sign):
    d = L*ratio
    x = np.arange(-2*d*n,2*d*n)/n
    z = np.zeros((2,2,len(x)),complex)
    h = np.zeros((2,len(x)))
    summary = {}
    for j,t in enumerate((typ,"S")):
        p = ss.model(t,L,{"large":.01,"tiny":.0001,"micro":1.e-5,"nano":1.e-6}.get(version,.001),
                     0 if version=="omit" else 2,version=="one")
        sol = ss.profile(p)
        summary[("probe","source")[j]] = ss.read(p,sol)
        if j==1 and not sign:
            continue
        r = (x-sign*d*j+2*d)%(4*d)-2*d
        y = abs(r)
        H = sol.x[-1]
        A,B,_,u,_,v,_ = sol.sol(np.minimum(y,H))
        z[j,0] = (A+1j*np.sign(r)*B)*(y<=H)
        z[j,1] = z[j,0].conj()
        for k,phi,rate,index in ((0,u,p.mu,3),(1,v,p.nu,5)):
            # Exponential continuation of both exterior tails on the ring.
            ref = min(7/rate,H)
            edge = sol.sol(ref)[index]
            phi = np.where(y>H,sol.y[index,-1]*np.exp(-rate*np.maximum(0.,y-H)),phi)
            h[k] += phi+edge*(np.exp(-rate*(4*d-y-ref))+np.exp(-rate*(4*d+y-ref)))/(-np.expm1(-4*d*rate))
    return p,x,z,h,np.zeros_like(h),summary


@njit
def steps(z,h,v,n,count,mu2,alpha,nu2,kap,P,multiplicity=3,rolling=False,rising=False):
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
                for j in range(2):
                    if side==0:
                        a,b,_x = c.phase(z[j,0,i],z[j,1,i],half)
                        a,b,rho = c.change(a,b,co,si)
                        tmp[j,0,rgt],tmp[j,1,left] = a,b
                    else:
                        a,b,rho = c.change(tmp[j,0,i],tmp[j,1,i],co,si)
                        a,b,_x = c.phase(a,b,half)
                        z[j,0,i],z[j,1,i] = a,b
                    mix += rho*(1 if j==0 else multiplicity)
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


def advance(p,z,h,v,n,count):
    steps(z,h,v,n,count,p.mu**2,p.alpha,p.nu**2,p.kappa,p.power)


def mark(wave,n):
    # Interpolate the zero in the core only. Do not follow radiation zeros.
    mid = wave.shape[1]//2
    a,b = wave[:,mid-7*n:mid+7*n+1]
    y = (a*b.conj()).imag
    k = np.flatnonzero((y[:-1]<=0)&(y[1:]>0))
    k = k[(k>=1)&(k<len(y)-2)]
    if not len(k):
        raise ArithmeticError("lost central reflector")
    i = k[np.argmax(abs(a[k])**2+abs(b[k])**2)]
    t = -y[i]/(y[i+1]-y[i])
    f,g,m,r = y[i-1:i+3]
    c1,c2,c3 = (-2*f-3*g+6*m-r)/6,(f-2*g+m)/2,(-f+3*g-3*m+r)/6
    for _ in range(3):
        t -= (g+t*(c1+t*(c2+t*c3)))/(c1+t*(2*c2+3*c3*t))
    if not -.01<=t<=1.01:
        raise ArithmeticError("reflector interpolation")
    return float((i+t)/n-7)


def observe(p,x,z,h,v,n,d):
    dx = 1/n
    dh = c.motion.derivative(h,dx)
    V = p.mu**2*np.exp(p.power*h[1])*h[0]**2
    grad = dh[0]**2+v[0]**2
    E = (grad+V)*.5/p.alpha
    P = -dh[0]*v[0]/p.alpha
    T = (grad-V)*.5/p.alpha
    if p.kappa:
        V = p.nu**2*h[1]**2
        grad = dh[1]**2+v[1]**2
        E += (grad+V)*.5/p.kappa
        P -= dh[1]*v[1]/p.kappa
        T += (grad-V)*.5/p.kappa
    m = np.exp(h[0]+h[1])
    qs = []
    for j in (0,1):
        a,b = z[j]
        f = c.motion.fields(z[j],dx,0.,m)
        E += (1+2*j)*f["E"]
        P += (1+2*j)*f["P"]
        T += (1+2*j)*(f["E"]-m*f["weight"])
        qs.append(dx*np.sum(f["Q"]))
        if j==0:
            pos = dx*np.sum(x*f["Q"])/qs[0]
    left,right = len(x)//2-n*d//2,len(x)//2+n*d//2
    impulse = dx*(np.sum(P[left+1:right])+.5*(P[left]+P[right]))
    return dict(E=float(dx*np.sum(E)),total=float(dx*np.sum(P)),cut=float(impulse),
                force=float(T[left]-T[right]),Q=float(qs[0]),heavy=float(qs[1]),
                position=float(pos),reflector=mark(z[0],n),rate=float(m[len(x)//2-8*n]))


def radar(t,x,f):
    station = cumulative_trapezoid(f/f[0],t,initial=0.)
    send,back = t-x-8,t+x+8
    take = (send>=0)&(back<=t[-1])
    a,b = [np.interp(u[take],t,station) for u in (send,back)]
    return .5*(a+b),.5*(b-a)


def acceleration(t,x):
    return float(2*np.polyfit(t-t.mean(),x,2)[0])


def fits(data,L,M):
    t = data["time"]
    delay = radar(t,data["reflector"],data["rate"])
    control = radar(t,data["reflector"],np.ones_like(t))
    out = {}
    for name,l,r in (("early",.5,2.),("main",1.,3.),("late",2.,3.5)):
        k = (t>=l*L)&(t<=r*L)
        a,b = np.flatnonzero(k)[[0,-1]]
        obj = dict(momentum=float(np.polyfit(t[k],data["cut"][k],1)[0]/M),
                   stress=float(trapezoid(data["force"][a:b+1],t[a:b+1])/((t[b]-t[a])*M)))
        for channel in ("position","reflector"):
            obj[channel] = acceleration(t[k],data[channel][k])
        for channel,(u,v) in (("radar",delay),("coordinate",control)):
            keep = (u>=l*L)&(u<=r*L)
            if np.count_nonzero(keep)<5:
                raise ArithmeticError("lost radar window")
            obj[channel] = acceleration(u[keep],v[keep])
        out[name] = obj
    return out


def trial(key):
    version,typ,L,ratio,orientation,mesh = key.split("_")
    L,ratio,n = int(L),int(ratio),int(mesh)
    sign = {"plus":1,"minus":-1,"silent":0}[orientation]
    d = ratio*L
    p,x,z,h,v,norm = prepare(typ,version,L,ratio,n,sign)
    rows = []
    for i in range(8*L+1):
        if i:
            advance(p,z,h,v,n,n//2)
        rows.append(observe(p,x,z,h,v,n,d))
    data = {k:np.array([a[k] for a in rows]) for k in rows[0]}
    t = data["time"] = np.arange(len(rows))/2
    stress = cumulative_trapezoid(data["force"],t,initial=0.)
    balance = data["cut"]-data["cut"][0]-stress
    mass = norm["probe"]["M"]
    source = norm["source"]["charge"]
    expected = .5*(p.alpha if p.one else p.kappa)*np.exp(-ratio)*source*norm["probe"]["R"]
    return dict(profile=norm,expected=expected,windows=fits(data,L,mass),
                coarse=fits({k:v[::2] for k,v in data.items()},L,mass),
                data={k:v.tolist() for k,v in data.items()},
                balance=float(max(abs(balance))),total=float(max(abs(data["total"]))),
                charge=float(max(np.ptp(data[k]) for k in ("Q","heavy"))),
                energy=float(max(abs(data["E"]/data["E"][0]-1))))


def reduce(rows,flags):
    out,series,eta = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        tag,n = k.rsplit("_",1)
        out.setdefault(tag,{})[int(n)] = v
        # Individual trial receipts retain the full half-unit histories.
        v["samples_every_four"] = {field:x[::8] for field,x in v.pop("data").items()}
        if v["charge"]>1.e-7 or v["energy"]>.01:
            flags.append(k+" conservation")
    for tag,panel in out.items():
        if len(panel)!=3:
            flags.append(tag+" incomplete")
            continue
        lo,mid,hi = [panel[n] for n in sorted(panel)]
        result = series[tag] = dict(expected=hi["expected"],energy=hi["energy"],
                        balance=hi["balance"],total=hi["total"],windows={})
        for window in hi["windows"]:
            obs = result["windows"][window] = {}
            for name in hi["windows"][window]:
                a,b,c0 = [v["windows"][window][name] for v in (lo,mid,hi)]
                first,last = (4*b-a)/3,(4*c0-b)/3
                obs[name] = dict(limit=last,mesh=abs(last-c0),gap=abs(last-first),
                                sampling=abs(c0-hi["coarse"][window][name]))
    for k,v in series.items():
        if "_X_" not in k or k.endswith("silent"):
            continue
        other = k.replace("_X_","_Y_")
        if other not in series:
            continue
        for window,records in v["windows"].items():
            result = eta.setdefault(k.replace("_X_","_"),{})
            sub = result[window] = {}
            for channel,A in records.items():
                B = series[other]["windows"][window][channel]
                x,y = A["limit"],B["limit"]
                if abs(x+y)<1.e-15:
                    flags.append(k+" unresolved "+channel)
                    continue
                sub[channel] = dict(value=2*(x-y)/(x+y),sensitivity=2*(A["gap"]+B["gap"])/abs(x+y))
    return dict(series=series,eta=eta)


if __name__=="__main__":
    scheduled.study("field-fall","field_fall",{k:sha(scheduled.AREA/k) for k in (
        "collective_forecast.md","second_scale.py","carrier.py","common_probe.py",
        "log_dressing.py")},trial,reduce)
