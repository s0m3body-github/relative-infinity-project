"""Replay both stretches on a full periodic domain through the mirror sector."""
from . import scheduled,spatial_history as spatial,slow_history as h,carrier as c,moment_response as m
from rip_queue.data import sha
import json
import numpy as np
from numba import njit
from math import sin,cos,log1p,exp,expm1

PRIOR = scheduled.AREA/"slow_history_results.json"


def release(n,ell):
    x = np.arange(24*n*ell+1)/n
    z = np.stack([c.profile(x,a,.9,1.) for a in m.p.BASE])
    z[:,:,-1] = z[:,:,-1].real
    return z,x


@njit
def space(phi,out,ell):
    j = len(phi)//2
    for i in range(j+1):
        out[ell*i] = .5*(log1p(phi[(j+i)%(2*j)])+log1p(phi[j-i]))
    if ell>1:
        for i in range(j):
            a,b = out[abs(i-1)*ell],out[i*ell]
            d,e = out[(i+1)*ell],out[(j-abs(j-i-2))*ell]
            for k in range(1,ell):
                r = k/ell
                out[i*ell+k] = (-r*(r-1)*(r-2)*a/6+(r+1)*(r-1)*(r-2)*b/2
                                -(r+1)*r*(r-2)*d/2+(r+1)*r*(r-1)*e/6)
    for i in range(len(out)):
        out[i] = expm1(out[i])


@njit
def advance(z,start,stop,n,factor,sub,tmp):
    # start and stop are mass offsets. On entry tmp is scratch.
    b = .5/n
    end = len(start)-1
    for i in range(end+1):
        a = b*(1+start[i]+(stop[i]-start[i])*sub/factor)
        ca,si = cos(a),complex(0.,-sin(a))
        for j in range(2):
            u,v,_r = c.phase(z[j,0,i],z[j,1,i],b)
            u,v,_r = c.change(u,v,ca,si)
            if i<end:
                tmp[j,0,i+1] = u
            if i>0:
                tmp[j,1,i-1] = v
    for j in range(2):
        tmp[j,0,0],tmp[j,1,end] = tmp[j,1,0],tmp[j,0,end]
    for i in range(end+1):
        a = b*(1+start[i]+(stop[i]-start[i])*(sub+1)/factor)
        ca,si = cos(a),complex(0.,-sin(a))
        for j in range(2):
            u,v,_r = c.change(tmp[j,0,i],tmp[j,1,i],ca,si)
            u,v,_r = c.phase(u,v,b)
            z[j,0,i],z[j,1,i] = u,v


@njit
def block(source,f,pi,n,kap,z,start,stop,tmp,signals,reference,at,count,ell,s):
    mid = len(f)//2
    delta = np.empty_like(start)
    current = start.copy()
    nxt = np.empty_like(start)
    for k in range(at,at+count):
        c.kernel(source,f,pi,n,kap,0.,1)
        space(f,stop,ell)
        if (k+1)%(n//8)==0:
            for j in range(2):
                reference[(k+1)//(n//8),j] = source[j,0,mid]+source[j,1,mid]
        if s>1:
            for i in range(len(start)):
                delta[i] = exp((log1p(stop[i])-log1p(start[i]))/s)
        for sub in range(s):
            if sub==s-1:
                nxt[:] = stop
            else:
                for i in range(len(start)):
                    nxt[i] = (1+current[i])*delta[i]-1.
            advance(z,current,nxt,n,1,0,tmp)
            current,nxt = nxt,current
            step = k*s+sub+1
            if step%(n//8)==0:
                for j in range(2):
                    signals[step//(n//8),j] = z[j,0,0]+z[j,1,0]
        start[:] = stop


def local(src,s,ell):
    mid = len(src.x)//2
    u,v = src.z[:,:,mid].T
    source = 2*np.real(np.vdot(u,v))
    m0 = 1+src.phi[mid]
    lap = src.n**2*(src.phi[mid-1]+src.phi[mid+1]-2*src.phi[mid])
    tt = (c.SPEED**2*lap-c.OMEGA**2*src.phi[mid]-src.kappa*source)/m0-(src.pi[mid]/m0)**2
    return np.cos(m.p.BASE)*(m0+np.array([m.K(a) for a in m.p.BASE])*(lap/m0/ell**2-tt/s**2)/m0)


def evolve(n,ell,s,T):
    src = c.initial(n,"base","low",0.,.5)
    z,x = release(n,ell)
    tmp = np.empty_like(z)
    start,stop = np.full_like(x,-.1),np.empty_like(x)
    signals = np.empty((T*s*8+1,2),complex)
    reference = np.empty((T*8+1,2),complex)
    signals[0] = reference[0] = z[:,:,0].sum(axis=1)
    def amounts():
        rho = np.sum(abs(z)**2,axis=1)
        return (2*rho.sum(axis=1)-rho[:,0]-rho[:,-1])/n
    q0 = amounts()
    rates = [local(src,s,ell)]
    error,tail = 0.,0.
    for i in range(T*4):
        block(src.z,src.phi,src.pi,n,src.kappa,z,start,stop,tmp,signals,reference,
              i*(n//4),n//4,ell,s)
        rates.append(local(src,s,ell))
        if (i+1)%16==0:
            error = max(error,float(max(abs(amounts()-q0))))
            tail = max(tail,float(2*np.sum(abs(z[:,:,x>16*ell])**2)/(n*q0.sum())))
    return signals,reference,np.stack(rates).T,float(abs(signals).min()),error,tail


def trial(key):
    ell,s,n = map(int,key.split("_"))
    z,source,rates,minimum,charge,tail = evolve(n,ell,s,240)
    p = h.q.phase_trace(z)
    ref = h.q.phase_trace(source)
    t0 = np.arange(961)/4
    ref = ref[:,::2]
    stages = spatial.edges(ref,t0)
    def readings(stride):
        phi = p[:,::stride]
        t = np.arange(phi.shape[1])*stride/(8*s)
        mapped = spatial.ratios(phi,t,stages)
        fast = spatial.ratios(phi,t,spatial.edges(phi,t))
        ppm,cycle = spatial.peak(fast)
        return dict(ppm=ppm,cycle=cycle,mapped=mapped,clock14=mapped[14])
    base = readings(2)
    inferred = spatial.ratios(spatial.phase(rates,t0),t0,stages)
    aligned = spatial.ratios(p[:,::2*s],t0,t0)
    sample = [readings(stride) for stride in (1,4)]
    signals = None
    if s%ell==0:
        signals = h.events(np.arange(960*s+1)/4,p[:,::2],t0,ref,s,48*s)
    return dict(**base,local=inferred,model_error=spatial.history_error(base["mapped"],inferred),
        matched=signals,quarter=aligned,charge=charge,tail=tail,minimum=minimum,
        sample=max(abs(r["ppm"]-base["ppm"]) for r in sample),
        mapped_sample=max(abs(spatial.history_error(r["mapped"],base["mapped"])["signed"]) for r in sample))


def reduce(rows,flags):
    old = json.loads(PRIOR.read_bytes())["rows"]
    out = {}
    for key,v in rows.items():
        ell,s,n = map(int,key.split("_"))
        if "lost" in v:
            continue
        if v["charge"]>1.e-9 or v["tail"]>.01 or v["minimum"]<1.e-6:
            flags.append(key+" localization or charge")
        u = {k:v[k] for k in ("ppm","cycle","clock14","sample","mapped_sample","model_error","matched")}
        if ell==1:
            u["archive"] = old[f"full_{s}_{n}"]["ppm"]
            u["change"] = abs(v["ppm"]-u["archive"])
        base = rows[f"1_1_{n}"]
        if s==ell and "lost" not in base:
            for k in ("mapped","quarter"):
                u[k+"_scaled"] = spatial.history_error(np.asarray(v[k])*s*s,base[k])
                u[k+"_peak"] = spatial.peak(v[k])
        if n>24:
            prior = rows[f"{ell}_{s}_{n//2}"]
            if "lost" not in prior:
                u["mesh"] = abs(v["ppm"]-prior["ppm"])
                u["windows"] = spatial.history_error(v["mapped"],prior["mapped"])
        out.setdefault(f"{ell}_{s}",{})[str(n)] = u
    return dict(groups=out)


if __name__=="__main__":
    scheduled.study("joint-stretch","joint_history",{**h.q.SOURCES,
        **{k:sha(scheduled.AREA/k) for k in ("moment_forecast.md","moment_response.py","slow_history.py",
                "spatial_history.py","slow_history_results.json","derivative_forecast.md")}},trial,reduce)
