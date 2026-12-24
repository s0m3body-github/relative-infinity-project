"""Log-mass pulses on three clocks with matched squared derivative integrals."""
from math import expm1,pi
import numpy as np
from numba import njit
from rip_queue.data import sha
from . import scheduled, pulse_variation as v, moment_response as m

J = 13*pi*pi/4
SHAPES = {"wave":1,"hump":0,"flat":3,"soft":4}
LENGTHS = (128,256,512,768,1024,1536,2048)


def drive(shape,samples):
    p = SHAPES[shape]
    x = np.arange(samples+1)*pi/samples
    if not p:
        return np.sqrt(2*J)/pi*np.sin(x)**2
    z = np.arange(128)*pi/128
    d = 2*pi*(p*np.sin(z)**(2*p-1)*np.cos(z)*np.cos(2*(p+1)*z)
              -(p+1)*np.sin(z)**(2*p)*np.sin(2*(p+1)*z))
    return np.sqrt(J/np.mean(d*d))*np.sin(x)**(2*p)*np.cos(2*(p+1)*x)


@njit
def rhs(u,y,w,f,D,out,B):
    N = len(u)
    if B==0.:
        v.rhs(u,y,w,f,D,out)
        for i in range(N):
            out[1,i] -= .5j*f*f*(u[-i]-w*u[i])
        return
    for b in range(2):
        a = B if b==0 else -B
        delta = expm1(a*f)
        for i in range(N):
            p,q = y[b,i],y[b,-i]
            partner = u[-i]
            mix = 2*(partner.conjugate()*q).real+a*abs(q)**2
            val = -1j*((1+delta)*(q-w*p)+delta/a*(partner-w*u[i])
                       -abs(partner)**2*p-mix*(u[i]+a*p))+D[8]*p
            for k in range(1,9):
                r = i+k if i+k<N else i+k-N
                val += (D[8+k]-D[k-1])*y[b,r]+(D[8+k]+D[k-1])*y[b,i-k]
            out[b,i] = val


@njit
def step(u,w,F,n,factor,late,D,B):
    N = len(u)
    mid = N//2
    h = n*factor
    y = np.zeros((2,N),np.complex128)
    z,k,total = np.empty_like(y),np.empty_like(y),np.empty_like(y)
    M = (len(F)-1)//2
    readings = np.empty(late+1)
    charges = np.zeros(2)
    for j in range(M+late*h+1):
        if j>=M and j%h==0:
            at = (j-M)//h
            if B==0.:
                readings[at] = 1.e-6*v.phase(u[mid],y[0,mid],y[1,mid],w)[1]
            else:
                x = (1+B*y[0,mid]/u[mid])*(1-B*y[1,mid]/u[mid])
                readings[at] = -.5*np.arctan2(x.imag,x.real)/w
            if at==0 or at==late:
                q,r = 0.,0.
                for i in range(N):
                    if B==0.:
                        q += 2*(u[i].conjugate()*y[0,i]).real
                        r += 2*(u[i].conjugate()*y[1,i]).real+abs(y[0,i])**2
                    else:
                        q += abs(u[i]+B*y[0,i])**2-abs(u[i])**2
                        r += abs(u[i]-B*y[1,i])**2-abs(u[i])**2
                charges[0] = max(charges[0],abs(2*q/n))
                charges[1] = max(charges[1],abs(2*r/n))
            if at==late:
                break
        for stage in range(4):
            t = 2*j+(0 if stage==0 else 2 if stage==3 else 1)
            rhs(u,y if stage==0 else z,w,F[t] if t<len(F) else 0.,D,k,B)
            for b in range(2):
                for i in range(N):
                    if stage==3:
                        y[b,i] += (total[b,i]+k[b,i])/(6*h)
                    else:
                        total[b,i] = k[b,i] if stage==0 else total[b,i]+2*k[b,i]
                        z[b,i] = y[b,i]+(.5 if stage<2 else 1.)*k[b,i]/h
    return readings,charges


def evolve(angle,F,T,L,n,factor,eps,B,late):
    x = np.arange(-L*n//2,L*n//2)/n
    u = m.p.c.profile(x,angle,1.,1.)[0]
    return step(u,np.cos(angle),F,n,factor,late,v.weights(n,eps),B)


SETTINGS = dict(low=(8,1,.5,0.),mid=(12,1,.5,0.),fine=(16,1,.5,0.),
                time=(12,2,.5,0.),strong=(12,1,1.,0.),
                full=(12,1,.5,.001),half=(12,1,.5,.0005))


def trial(key):
    shape,T,case = key.split("_")
    T = int(T)
    n,factor,eps,B = SETTINGS[case]
    F = drive(shape,2*T*n*factor)
    z = [evolve(a,F,T,384,n,factor,eps,B,512) for a in (.6,.85,m.MATCH)]
    def read(q):
        y = z[0][0]-z[q][0]
        return dict(cut=float(y[0]),end=float(y[-1]),
                    mean=float(np.mean(.5*(y[256:-1]+y[257:]))),
                    span=float(np.ptp(y[256:])),slope=float((y[-1]-y[256])/256),
                    history=y[::16].tolist())
    return dict(base=read(1),matched=read(2),charge=float(np.max([x[1] for x in z])),
                target=(m.K(.85)-m.K(.6))*J*1.e-6/T)


def reduce(rows,flags):
    out = {}
    for key,row in rows.items():
        if "lost" not in row and row["charge"]>(1.e-8 if key.endswith(("full","half")) else 1.e-3):
            flags.append(key+" charge")
    for shape in SHAPES:
        for clock in ("base","matched"):
            table = out[shape+"_"+clock] = {}
            for T in LENGTHS:
                cases = {k.split("_")[-1]:r for k,r in rows.items()
                         if k.startswith(f"{shape}_{T}_") and "lost" not in r}
                if "fine" not in cases or "mid" not in cases:
                    continue
                target = cases["fine"]["target"]
                item = table[str(T)] = dict(target=target,span=cases["fine"][clock]["span"])
                for name in ("cut","mean","end"):
                    values = {k:r[clock][name] for k,r in cases.items()}
                    q = values["fine"]
                    data = item[name] = dict(phase=q,relative_to_base=q/target,cubic=q*T**3,
                                            mesh=abs(q-values["mid"]))
                    for case in ("low","time","strong"):
                        if case in values:
                            data[case] = abs(values[case]-values["mid"])
                    if "half" in values and "full" in values:
                        data.update(full=values["full"],half=values["half"],
                            amplitude_change=abs(values["full"]-4*values["half"]),
                            nonlinear_change=abs(values["full"]-values["mid"]))
                    if str(T//2) in table and q:
                        data["suppression"] = table[str(T//2)][name]["phase"]/q
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("pair-memory","pair_memory",{**m.f.SOURCES,**{k:sha(scheduled.AREA/k) for k in (
        "extended_forecast.md","pulse_variation.py","moment_response.py","pulse_duration.py")}},trial,reduce)
