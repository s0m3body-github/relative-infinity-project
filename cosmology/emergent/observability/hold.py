"""Finite pilot, reciprocal angular impulses, step controller and retained histories."""
import sys
import numpy as np
from rip_queue.data import sha
from . import aperture, local

w,T,D,V = np.pi/8,24.,np.pi/4,np.pi/256
HEIGHTS = {"H":(4/21,11/21),"B":(1/5,8/15)}
METHODS = {"rk":(4,24),"verlet":(32,128)}
SHARDS = {1024:8,256:2,128:1,512:2}
FILES = ("hold-forecast.md","public_hold_push.json","pilot-forecast.md","public_pilot_push.json",
         "hold.py","hold_score.py","test_hold.py")


def sources():
    return {f:sha(local.AREA/f) for f in FILES}


def targets():
    r = 42.25/T
    a = np.sqrt(198.)-14
    floor = 37/288*(w/T)**2
    return dict(immediate=13/32,coast=13/32-(.75*r-1)**2/(6*r),optimum=w*w/(D*V*T),
                timed_floor=floor,cylinder_floor=floor+(28*a**3/3+a**4/2)/12*(w/T)**2)


def lift(x):
    return x-2*np.pi*np.floor((x+np.pi)/(2*np.pi))


def aligned(x,v):
    a = lift(x)
    return (abs(a)<=w)&(abs(a+T*v)<=w)


def evolve(x,v,k,duration,method,steps):
    dt = duration/steps
    if method=="verlet":
        for _ in range(steps):
            x = x+.5*dt*v
            v = v-k*dt*np.sin(x)
            x = x+.5*dt*v
        return x,v
    assert method=="rk"
    for _ in range(steps):
        a = -k*np.sin(x)
        u = v+.5*dt*a
        b = -k*np.sin(x+.5*dt*v)
        z = v+.5*dt*b
        c = -k*np.sin(x+.5*dt*u)
        r = v+dt*c
        d = -k*np.sin(x+dt*z)
        x = x+dt/6*(v+2*u+2*z+r)
        v = v+dt/6*(a+2*b+2*c+d)
    return x,v


def timed(x,v,method,steps,back=False,schedule="H",ledger=None):
    f = -1 if back else 1
    initial = .5*v*v
    incoming,outgoing = x*0,x*0
    err = 0.
    for i,k in enumerate(HEIGHTS[schedule][::f]):
        if i:
            x = x+42*f*v
        incoming = incoming+k*(1-np.cos(x))
        x,v = evolve(x,v,k,f/8,method,steps)
        outgoing = outgoing+k*(1-np.cos(x))
        err = max(err,float(abs(incoming-outgoing+initial-.5*v*v).max()))
    if ledger is not None:
        ledger.update(supplied=incoming,recovered=outgoing)
    return x,v,incoming-outgoing,err


def moving(x,v,E,E0,method,steps,schedule="H",ledger=None):
    # At steps the finite energy jump changes P, not theta or the angular momenta.
    # A failed entry ends there, with reflected P. A censored trial stops on
    # the incident side of the long crossing. No energy is silently discarded.
    x,v,J = x.copy(),v.copy(),E.copy()
    initial = E+v*v/2
    status = np.zeros(x.size,dtype=int)
    elapsed,supply,recover = x*0,x*0,x*0
    err,peak = 0.,0.
    for i,k in enumerate(HEIGHTS[schedule]):
        idx = np.flatnonzero(status==0)
        if not idx.size:
            break
        if i:
            drift = 42*np.sqrt(E0/J[idx])
            x[idx] += drift*v[idx]
            elapsed[idx] += drift
        U = k*(1-np.cos(x[idx]))
        through = J[idx]-U
        status[idx[through<=0]] = i+1
        status[idx[(through>0)&(through<E0/4096)]] = 3+i
        good = status[idx]==0
        idx,U,through = idx[good],U[good],through[good]
        duration = .125*np.sqrt(E0/through)
        elapsed[idx] += duration
        supply[idx] += U
        # Resolve slow but transmitted cases at comparable time steps.
        for j in range(7):
            mask = (duration<=.125*2**j)
            if j:
                mask &= duration>.125*2**(j-1)
            take = idx[mask]
            if not take.size:
                continue
            x[take],v[take] = evolve(x[take],v[take],k,duration[mask],method,steps*2**j)
        if idx.size:
            out = k*(1-np.cos(x[idx]))
            recover[idx] += out
            J[idx] = through+out
            err = max(err,float(abs(J[idx]+.5*v[idx]**2-initial[idx]).max()))
            peak = max(peak,float(U.max()),float(out.max()))
    if ledger is not None:
        ledger.update(supplied=supply,recovered=recover)
    return x,v,J,elapsed,status,err,peak


def grid():
    for method,levels in METHODS.items():
        for steps in levels[::-1]:
            for n,pieces in SHARDS.items():
                for j in range(pieces):
                    for k in HEIGHTS:
                        yield f"{k}_{n}_{method}_{steps}_{j}"
    for j in range(4):
        for k in HEIGHTS:
            yield f"{k}_0_rk_24_{j}"


def repeat(x,v,case,method,steps,k,cycles):
    E0 = {"low":.03,"mid":4.,"high":64.}.get(case)
    E = np.full_like(x,E0 or 0.)
    elapsed = v*0
    original = v*v/2+E
    records = []
    for i in range(cycles):
        if not v.size:
            break
        count = v.size
        timing = {}
        if E0:
            x,v,E,dt,status,err,peak = moving(x,v,E,E0,method,steps,schedule=k,ledger=timing)
            wait = 25*np.sqrt(E0/E)
            status[(status==0)&(wait<T)] = 5
        else:
            wait = np.full_like(v,25.)
            dt = np.full_like(v,42.25)
            err = peak = 0.
            status = np.zeros(v.size,dtype=int)
            if case=="timed":
                x,v,W,err = timed(x,v,method,steps,schedule=k,ledger=timing)
                original = original+W
            else:
                x = x+dt*v
                timing.update(supplied=v*0,recovered=v*0)
        elapsed = elapsed+dt
        active = status==0
        ok = aligned(x,v)&active
        reach = (abs(lift(x))<=w)&active
        here = dict(tried=count,held=int(ok.sum()),inside=int(reach.sum()),active=int(active.sum()),
                    first=int((status==1).sum()),second=int((status==2).sum()),
                    censor_first=int((status==3).sum()),censor_second=int((status==4).sum()),
                    short=int((status==5).sum()),peak_step=peak,max_error=err,
                    max_cumulative=float(abs(E+v*v/2-original).max()),
                    max_elapsed=float(elapsed.max()),min_energy=float(E.min()),
                    sum_energy=float(E.sum()),sum_elapsed=float(elapsed.sum()),
                    sum_cross_time=float(dt[active].sum()),sum_squares=float((v[ok]**2).sum()),
                    sum_momentum=float((2*np.sqrt(E*(E0 or 0.))*np.where(
                        (status==1)|(status==2),-1,1)).sum()),
                    sum_supplied=float(timing["supplied"].sum()),sum_recovered=float(timing["recovered"].sum()))
        records.append(here)
        x,v,E,elapsed,original = [(item[active]) for item in
                                 (x+v*wait,v,E,elapsed+wait,original)]
    return records


def trial(part):
    k,n,method,steps,j = part.split("_")
    n,steps,j = int(n),int(steps),int(j)
    if n:
        a = (2*np.arange(n)+1)/n-1
        x,v = np.meshgrid(a*D,np.array_split(a*V,SHARDS[n])[j])
        x,v = x.ravel(),v.ravel()
    else:
        rng = np.random.default_rng(202612250+j)
        x,v = rng.uniform(-1,1,(2,65536))
        x,v = x*D,v*V
    rows = {}
    for case in (("timed","free","low","mid","high") if n else ("timed","free")):
        cycles = 16 if n in (128,256) and case!="high" else 1
        rows[case] = repeat(x,v,case,method,steps,k,cycles)
    return dict(part=part,sources=sources(),size=len(x),immediate=int(aligned(x,v).sum()),rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        from .hold_score import reduce_trials
        reduce_trials()
