"""One mechanical profile with positive waits and independently oriented output ports."""
from fractions import Fraction
from math import pi

import numpy as np

from ....decision import rotate
from ...crossing import E0
from ...spectrum import TURN
from ..internal import Contact
from ..pointer import transit
from .approach import H, Path, settle
from .passage import contacts, timed

N=16


def design(n,h):
    """Signed weights attaining the highest-harmonic gain for all lower modes."""
    if n<1 or h==0:
        raise ValueError("use the single contact for zero shift")
    j=np.arange(2*n)
    b=abs(h)/4
    phi=np.arctan(n*b)
    theta=(phi+j*pi)/n
    weights=(-1.)**j*(b*np.sin(phi)/(4*n))/np.sin(theta/2)**2
    return (np.sign(h)*4*theta)%TURN,weights,float(np.hypot(1.,n*b))


def pointer(arrivals,size):
    """Exact sum of the supplied binary momenta. Withhold both words until all arrive."""
    used=set()
    total=Fraction()
    digital=0
    for port,momentum in arrivals:
        if not 0<=port<size or port in used:
            raise ValueError("unexpected port")
        used.add(port)
        total+=Fraction(float(momentum))
        digital+=round(float(momentum))
    if len(used)!=size:
        return None
    return float(total),round(total),digital


def assemble(impulses,exits):
    # Shape is (histories, two banks, arrivals per bank). No age labels or velocities.
    values=[]
    for p,t in zip(impulses,exits,strict=True):
        dual=[]
        for parts,times in zip(p,t,strict=True):
            ordered=[(int(i),parts[i]) for i in np.argsort(times)]
            word=pointer(ordered,len(parts))
            if word!=pointer(reversed(ordered),len(parts)) or pointer(ordered[:-1],len(parts)) is not None:
                raise ValueError("gate lost the first mark")
            dual.append(word)
        (a,m,u),(b,n,v)=dual
        ta,tb=map(float,np.max(t,axis=1))
        values.append(dict(raw=[a,b],marks=[m,n],separate=[u,v],
                           answer=settle(m,n,ta,tb,False),digital=settle(u,v,ta,tb,False),
                           ready=max(ta,tb),hold=max(ta,tb)-float(np.min(t))))
    return values


def readings(x):
    first,w,gain=design(N,H)
    last,_,_=design(N,-H)
    nominal=np.stack((first,last))
    flags=[]
    results={}
    limits={}
    for key,scale,bias in (("primary",gain,0.),("detuned",gain,.01),("unboosted",1.,0.)):
        # Align the positive shift with A+hB in the continuous comparison.
        waits=nominal if key!="unboosted" else np.column_stack((nominal,[H,TURN-H]))
        t=Contact(scale*contacts()["full"])
        shape=(len(x),)+waits.shape
        paths=[Path(float(d),bias=bias) for d in waits.flat]*len(x)
        z=np.repeat(x/np.sqrt(2.),waits.size,axis=0)
        start=rotate(z,np.array([p.wait for p in paths])[:,None])
        low=transit(start,t,1024,energy=E0/2)
        high=transit(start,t,2048,energy=E0/2)
        second,time,defect=timed(z,E0/2,paths,t,2048)
        error=float(max(max(abs(high.kick-second)),max(abs(high.kick-low.kick))))
        balance=float(max(max(abs(high.defect)),max(abs(defect))))
        kicks=high.kick.reshape(shape)
        clock=time.reshape(shape)
        # Homogeneity leaves trajectories and elapsed times unchanged. Divide
        # both masses and energies. Orient each physical momentum at the meter.
        weighted=kicks[:,:,:2*N]*(w/gain)
        check=second.reshape(shape)[:,:,:2*N]*(w/gain)
        track=clock[:,:,:2*N]
        sums=assemble(weighted,track)
        controls=assemble(check,track)
        issues=[i for i,(a,b) in enumerate(zip(sums,controls,strict=True))
                if a["marks"]!=b["marks"] or a["separate"]!=b["separate"]]
        differing=np.argwhere(np.rint(weighted)!=np.rint(check)).tolist()
        if key=="unboosted":
            results["ordinary"]=assemble(kicks[:,:,-1:],clock[:,:,-1:])
            if not np.array_equal(np.rint(kicks[:,:,-1]),np.rint(second.reshape(shape)[:,:,-1])):
                flags.append("ordinary words")
        if max(error,balance)>.01 or issues or differing:
            flags.append(["numerics",key])
        limits[key]=dict(error=error,defect=balance,issues=issues,individual=differing)
        results[key]=sums
        if key=="primary":
            results["signed"]=weighted.tolist()
            results["exit"]=track.tolist()
    return dict(flags=flags,readings=results,checks=limits)
