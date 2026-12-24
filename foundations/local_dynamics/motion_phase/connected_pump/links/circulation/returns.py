"""Can a single real displacement and its return carry local phase and measured drift?"""
import math
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from ... import pump,trials
from .. import protocol
from . import grid

# sites, maximum operator step, idle return period, spatially uniform energy offset
SETTINGS={"four":(20,.44,4,0.),"three":(20,.44,3,0.),"six":(20,.44,6,0.),
          "offset":(20,.44,4,10.),"time":(20,.22,4,0.),"space":(28,.44,4,0.)}
PLANS={"return":(grid.TARGETS,32),"image":(grid.CONTROLS,8)}
WIDTH=24


def coefficients(period):
    if period not in (3,4,6):
        raise ValueError(period)
    w=2*np.pi/period
    return w,{3:-.5,4:0.,6:.5}[period],math.sin(w)


def prepare(tag,n,ks,dt,period,offset,*,order=0,origin=0.):
    """Positive-frequency launch, normalized to unit signed action per momentum.

    Column zero is the Bloch transform. Column one differentiates it with respect
    to k to read back the first moment on an infinite array. It has no feedback.
    """
    if order not in (0,1) or ((order or origin) and tag!="fast"):
        raise ValueError("unregistered launch")
    _,c,s=coefficients(period)
    J=(n/np.pi)**2
    past=[]
    present=[]
    for k in ks:
        H=pump.matrices(tag,np.array([origin]),n,k,1.)[0]
        E,U=np.linalg.eigh(H)
        if order==1:
            # Bring the prepared mode to column zero, retaining all other modes
            # for the derivative, including the lower neighbour.
            E[[0,1]]=E[[1,0]]
            U[:,[0,1]]=U[:,[1,0]]
        u=U[:,0]*np.exp(-1j*np.angle(U[0,0]))
        if abs(u[0])<1e-7 or np.min(abs(E[1:]-E[0]))<1e-9:
            raise ValueError("ambiguous preparation")
        dH=np.zeros_like(H)
        dH[-1,0]=1j*H[-1,0]
        dH[0,-1]=dH[-1,0].conjugate()
        eprime=np.vdot(u,dH@u).real
        du=U[:,1:]@((U[:,1:].conj().T@(dH@u))/(E[0]-E[1:]))
        du-=1j*np.imag(du[0]/u[0])*u
        omega=np.arccos(c-s*dt*(E[0]+offset))
        rate=s*dt*eprime/np.sin(omega)
        scale=np.sqrt(s/np.sin(omega))
        a=u*scale
        da=scale*(du-.5*rate/np.tan(omega)*u)
        present.append([a,da])
        past.append(np.exp(1j*omega)*np.array([a,da+1j*rate*a]))
    return tuple(np.asarray(z).transpose(2,1,0).copy() for z in (past,present))


def snapshot(last,now,c,s):
    # Images sum two launch quadratures. Only real displacements at two adjacent
    # steps are required to form the intensity at a physical site.
    a=(last-(c-1j*s)*now)/(2j*s)
    b=now-a
    def read(z):
        weight=abs(z[:,0])**2
        moment=(np.arange(len(z))/len(z))@weight-(z[:,0].conj()*z[:,1]).imag.sum(axis=0)
        return weight,moment
    x,m=read(a)
    y,n=read(b)
    return x-y,m-n,(x+y).sum(axis=0),m+n


def block(tag,ms,count,ks,n,limit,period,offset,*,order=0,origin=0.):
    _,c,s=coefficients(period)
    J=(n/np.pi)**2
    # All protocols have -60 <= V <= 0. Keep one step for all offsets.
    bound=max(4*J+10,60.)
    if not (0<limit and abs(c)+s*limit<1 and 0<=offset<=10 and ms>0):
        raise ValueError("unstable frozen mode or invalid drive")
    steps=4*math.ceil(ms*pump.RATE*bound/(4*limit))
    dt=ms*pump.RATE/steps
    last,now=prepare(tag,n,ks,dt,period,offset,order=order,origin=origin)
    initial,start,initial_signal,initial_moment=snapshot(last,now,c,s)
    phase=np.exp(1j*ks)
    tlink=2*s*dt*J
    boundary=tlink*phase
    location=np.arange(n)/n
    shape=np.cos(2*np.pi*location)**2
    flux=np.zeros(len(ks))
    error=mismatch=0.
    rows=[]
    for _ in range(count):
        for chunk in range(0,steps,2048):
            t=(np.arange(chunk,min(chunk+2048,steps))+.5)/steps
            short,long,phi=pump.schedule(tag,t+origin)
            V=-short*shape-long[:,None]*np.cos(np.pi*location-phi[:,None])**2+offset
            for diagonal in (2*c-2*s*dt*(2*J+V)):
                # q_next = (2 cos(w) - 2 sin(w) dt H) q_now - q_last.
                # At the two cell ends differentiate the Bloch factors as well.
                nxt=diagonal[:,None,None]*now-last
                nxt[1:]+=tlink*now[:-1]
                nxt[:-1]+=tlink*now[1:]
                right=boundary*now[0]
                left=boundary.conj()*now[-1]
                nxt[-1]+=right
                nxt[0]+=left
                nxt[-1,1]+=1j*right[0]
                nxt[0,1]-=1j*left[0]
                flux+=(now[-1,0].conj()*right[0]).imag/s
                last,now=now,nxt
        signed,position,signal,moment=snapshot(last,now,c,s)
        shift=position-start
        from_flux=flux+location@(signed-initial)
        error=max(error,float(max(abs(signed.sum(axis=0)-1))))
        mismatch=max(mismatch,float(max(abs(shift-from_flux))))
        rows.append((shift,flux.copy(),signal,moment,initial_signal,initial_moment,
                     np.maximum(-signed,0).sum(axis=0)))
    if error>1e-7 or mismatch>1e-6 or not np.isfinite(rows).all():
        raise ArithmeticError(f"lost action or current {error} {mismatch}")
    names=("position","crossing","signal","moment","initial_signal","initial_moment","negative")
    return dict(zip(names,np.array(rows).transpose(1,2,0)),steps=steps,conservation=error,
                flux_error=mismatch,operator_step=dt*bound)


def observe(data):
    signal=data["signal"].mean(0)
    image=data["moment"].mean(0)/signal-data["initial_moment"].mean(0)/data["initial_signal"].mean(0)
    return dict(position=data["position"].mean(0),image=image)


def summarize(path,data):
    r=grid.summarize(path,data)
    tag=protocol.setting(path)[0]
    image=observe(data)["image"]
    fit=trials.fitted(image)
    shifts={}
    for size in r["sampling"]:
        stride=len(data["position"])//int(size)
        trials_by_shift=np.stack([observe({k:v[j::stride] for k,v in data.items()})["image"]
                                  for j in range(stride)])
        shifts[size]=dict(per_cycle=np.max(abs(trials_by_shift-image),axis=0).tolist(),
                          max_shift=max(abs(trials.fitted(q)-fit) for q in trials_by_shift))
    r["detector"]=dict(position=image.tolist(),fit=fit,measurement=pump.score(tag,fit),
                       signed_difference=fit-r["fit"],sampling=shifts)
    return r


def checks():
    from . import test_return
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_return)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("return law")


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="pilot":
        checks()
        tag,ms,count=protocol.setting("fast2")
        raw=block(tag,ms,count,grid.nodes(24),*SETTINGS["four"])
        evidence("pilot",summarize("fast2",{k:v for k,v in raw.items() if not np.isscalar(v)}))
    elif mode=="score":
        checks()
        key=args[0]
        paths,parts=PLANS[key]
        evidence("summary",grid.collect("drift-"+key,paths,SETTINGS,parts,WIDTH,analyze=summarize))
    else:
        path,setting,part=args
        paths,parts=PLANS[mode]
        if path not in paths:
            raise ValueError(path)
        evidence("sector",grid.packet(path,setting,int(part),parts,WIDTH,lambda ks:
                    block(*protocol.setting(path),ks,*SETTINGS[setting])))
    verdict("diagnostic")
