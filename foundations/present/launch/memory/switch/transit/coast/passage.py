"""Two-arm crossings with a continuously moving memory during the approach."""
from functools import lru_cache

import numpy as np

from ....decision import rotate
from ...crossing import E0, NoCrossing
from ...spectrum import TURN
from ...temporary import FREQ
from ..internal import Contact
from ..pointer import transit
from ..veto.trial import profiles
from .approach import FLIP, return_check


def contacts():
    p=profiles()
    a=p["full"]
    return dict(single=a,full=a,early=p["early"],late=p["late"],
                fold=FLIP[:,None]*a*FLIP[None,:])


@lru_cache(maxsize=128)
def integrated_entry(path):
    if path.back:
        delay,v,_=return_check(path,2048)
    else:
        delay,v=0.,path.speed
    return delay+path.lead/v,v


def timed(x,energy,paths,t,n):
    """Individual parts in time. Keep a clock for the instant of first exit."""
    waits,speeds=map(np.asarray,zip(*(integrated_entry(p) for p in paths)))
    r=np.array([p.relative for p in paths])
    shift=r*waits/TURN
    springs=rotate(x,waits[:,None])
    # Eight oscillator pairs, s, z1, z2, and the three corresponding momenta.
    y=np.column_stack((springs,np.zeros(len(r)),shift,-shift,2*energy*speeds,energy*r,-energy*r))
    elapsed=np.zeros_like(waits)

    def rhs(state):
        if np.any(state[:,16]>1+1.e-12) or np.any(state[:,19]<=0.):
            raise NoCrossing("lost the return carrier")
        d,e=t.slope(state[:,16:17])
        q=state[:,:16:2]
        u=np.tanh(16*(state[:,17:18]-state[:,18:19]))
        force=np.einsum("nij,nj->ni",d,q)
        longitudinal=u*np.einsum("ni,nij,nj->n",q,e,q)[:,None]/64
        lateral=(1-u*u)*np.sum(q*force,axis=1,keepdims=True)/4
        dy=np.empty_like(state)
        dy[:,:16:2]=TURN*FREQ*state[:,1:16:2]
        dy[:,1:16:2]=TURN*FREQ*(u*force/32-q)
        dy[:,16]=state[:,19]/(2*energy)
        dy[:,17:19]=state[:,20:22]/energy
        dy[:,19:]=np.hstack((longitudinal,lateral,-lateral))
        return dy

    for _ in range(4*n+100):
        gap=1-y[:,16]
        if max(gap)<=2.e-14:
            break
        h=np.minimum(1/n,.9*2*energy*np.maximum(gap,0)/y[:,19])[:,None]
        a=rhs(y)
        b=rhs(y+h*a/3)
        c=rhs(y+h*(b-a/3))
        d=rhs(y+h*(a-b+c))
        y+=h*(a+3*b+3*c+d)/8
        elapsed+=h[:,0]
    else:
        raise NoCrossing("missed exit")
    if (not np.all(np.isfinite(y)) or np.any(y[:,16]>1+1.e-12) or np.any(y[:,19]<=0.)):
        raise NoCrossing("bad exit")
    f,a,b=y[:,19:].T
    # Compare against the launch, including the complete wait.
    reserve=np.array([energy*(p.speed**2+p.relative**2) for p in paths])
    defect=.5*np.sum((y[:,:16]-x)*(y[:,:16]+x),axis=1)
    defect+=(f*f/2+a*a+b*b)/(2*energy)-reserve
    return a-b,waits+TURN*elapsed,defect


def measure(x,arrangements):
    """Use one integration for identical independent starts, never share a register."""
    flags=[]
    checks={}
    outputs={}
    size=len(x)
    for name,matrix in contacts().items():
        ports=list(dict.fromkeys(p for pair in arrangements.values() for p in pair if p.contact==name))
        if not ports:
            continue
        t=Contact(matrix)
        single=name=="single"
        scale=1 if single else .5
        energy=E0*scale
        paths=[p.path for p in ports for _ in x]
        z=np.tile(np.sqrt(scale)*x,(len(ports),1))
        initial=rotate(z,np.array([p.wait for p in paths])[:,None])
        v,r,pos=(np.array([getattr(p,k) for p in paths]) for k in ("speed","relative","offset"))

        def location(n):
            return transit(initial,t,n,np.hypot(v,r),np.arctan2(r,v),pos,energy=energy)

        low,high=location(1024),location(2048)
        kick,exit_time,defect=timed(z,energy,paths,t,2048)
        errors=np.maximum(abs(low.kick-high.kick),abs(kick-high.kick))
        issues=np.flatnonzero(np.rint(kick)!=np.rint(high.kick))
        mismatch=[[ports[i//size].path.wait,int(i%size),float(high.kick[i]),float(kick[i])]
                  for i in issues]
        limit=float(max(max(abs(high.defect)),max(abs(defect))))
        checks[name]=dict(error=float(max(errors)),defect=limit,mismatch=mismatch)
        if mismatch or max(limit,max(errors))>.01:
            flags.append(["numerics",name])
        for i,p in enumerate(ports):
            sl=slice(i*size,(i+1)*size)
            outputs[p]=(high.kick[sl],exit_time[sl],high.state[sl])

    readings={}
    for key,pair in arrangements.items():
        records=[outputs[p] for p in pair]
        readings[key]=np.column_stack([r[k] for k in (0,1) for r in records]).tolist()
    results=dict(flags=flags,readings=readings,checks=checks)
    if "fold100" in arrangements:
        # A later reference triggered by its own carrier exit, versus one
        # comparing the banks on the same physical time slice after both exits.
        long=outputs[arrangements["return100"][0]]
        short=outputs[arrangements["fold100"][0]]
        first=rotate(long[2],TURN/8)
        second=rotate(short[2],TURN/8)
        common=rotate(second,(long[1]-short[1])[:,None])
        results["reference"]=np.column_stack((first[:,0],second[:,0],
                                             np.max(abs(first-common),axis=1))).tolist()
    return results
