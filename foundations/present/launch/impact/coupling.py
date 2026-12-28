"""Reduced phase oscillators riding fixed translates of the same measured motion."""
from functools import lru_cache
import json
from math import sin, sqrt
import numpy as np
from .assess import HERE

MODES={"B":0., "C":.01, "D":.15, "E":.15, "continuous":.15}


@lru_cache(maxsize=4)
def paths(d,orientation):
    if not orientation:
        t=np.arange(16*(d+208)+1)/16
        return t*0,t*sqrt(.84)
    track=json.loads((HERE/"carrier.json").read_text())[f"train_16_{d}_1_0"]
    x,a=np.array(track).T
    return orientation*x,a-a[0]


def run_chain(x,a,d,arm,n,mode,links,offset):
    """The solver schedules transmitted samples by null intersection.
    The readout dynamics use the arriving phases and a local oscillator only.
    """
    t=np.arange(round((d+208)*n)+1)/n
    knots=np.arange(len(x))/16
    x,a=np.interp(t,knots,x),np.interp(t,knots,a)
    paths={s:t-s*x for s in (-1,1)}
    if any((np.diff(y)<=0).any() for y in paths.values()):
        raise ValueError("non-timelike trajectory")
    def delay(s):
        y=paths[s]
        sent=np.interp(y-arm,y,t,left=-1.)*n
        lo=np.floor(sent).astype(int)
        frac=sent-lo
        if not (lo+1 < np.arange(len(t)))[sent>=0].all():
            raise ValueError("feedback needs a past input")
        return lo,frac
    ret=[delay(s) for s in (-1,1)]
    theta=np.zeros((3,len(t)))
    theta[2,0]=offset
    k=MODES[mode]
    first=(d+48 if mode=="E" else 20)*n
    last=(d+48)*n if mode in ("C","D") else len(t)
    def read(direction,sender,i):
        j,b=ret[direction][0][i],ret[direction][1][i]
        if j<0 or j+1>=i:
            raise ValueError("no received signal")
        return (1-b)*theta[sender,j]+b*theta[sender,j+1]
    def drive(i,p):
        rear=sin(read(0,1,i)-p[0])
        front=sin(read(1,1,i)-p[2])
        centre=0.
        if links=="both":
            centre=.5*(sin(read(1,0,i)-p[1])+sin(read(0,2,i)-p[1]))
        return k*np.array((rear,centre,front))

    for i,da in enumerate(np.diff(a)):
        p=theta[:,i]
        next_free=p+da
        if first<=i<last and k:
            change=drive(i,p)
            theta[:,i+1]=next_free+(change+drive(i+1,next_free+change/n))/(2*n)
        else:
            theta[:,i+1]=next_free
    def measure(start):
        emit=np.arange(d+start,d+start+21)
        stamps,arrivals=[],[]
        for s,j in ((-1,0),(1,2)):
            y=paths[s]
            hit=np.interp(y[emit*n]+arm,y,t,right=np.nan)
            stamps.append(np.interp(hit,t,theta[j]))
            # Records are copied into an immediate light-speed reply.
            back=paths[-s]
            arrived=np.interp(np.interp(hit,t,back)+arm,back,t,right=np.nan)
            if not np.all((arrived>hit)&(hit>emit)):
                raise ValueError("missing return")
            arrivals.append(arrived)
        gap=stamps[1]-stamps[0]
        principal=np.angle(np.exp(1j*gap))
        rms=lambda z:float(np.mean(z**2)**.5)
        return dict(mean=float(gap.mean()),rms=rms(gap),wrapped=rms(principal),
                    slice=float(np.mean(theta[2,emit*n]-theta[0,emit*n])),
                    minimum_return=float(np.min(np.maximum(*arrivals)-emit)),
                    first=[float(stamps[0][0]),float(stamps[1][0]),
                           float(arrivals[0][0]),float(arrivals[1][0])],
                    gaps=gap.tolist())
    return dict(early=measure(84),late=measure(176),
                first_delay=float(min(first/n-(j[first]+b[first])/n for j,b in ret)),
                slowest=float(n*np.diff(theta,axis=1).min()))
