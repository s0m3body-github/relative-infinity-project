"""Physical releases and two independently integrated contacts before meter access."""
import numpy as np

from ....decision import rotate
from ...balance import split
from ...crossing import E0, J
from ...releases import matrix
from ..internal import Contact, direct
from ..pointer import transit


def profiles():
    a=matrix("full")/4
    b=J.T@a+a@J
    b=(b+b.T)/2
    return dict(full=a,mirror=-a,early=a+b/16,late=-a+b/16,
                narrow=a+b/64,other=-a+b/64)


def fly(x,a,forward,relative,energy):
    """Solve physical half-mass arms and check in independent particle coordinates.

    In the time solver only, scale up x by sqrt(E0/energy) and the mass and
    incoming energy by E0/energy. Homogeneity leaves the paths unchanged.
    Convert each momentum and the energy error back to the physical units.
    """
    t=Contact(a)
    speed=np.hypot(forward,relative)
    tilt=np.arctan2(relative,forward)
    low=transit(x,t,1024,speed,tilt,energy=energy)
    high=transit(x,t,2048,speed,tilt,energy=energy)
    ratio=energy/E0
    check=direct(x/np.sqrt(ratio),t,2048,forward,0.,relative)
    control=check.difference*ratio
    return dict(value=high.kick.tolist(),time=control.tolist(),
                error=float(max(max(abs(high.kick-low.kick)),max(abs(high.kick-control)))),
                defect=float(max(max(abs(high.defect)),ratio*max(abs(check.defect)))),
                mismatch=np.flatnonzero(np.rint(high.kick)!=np.rint(control)).tolist())


def launch(x,stress=False,wait=False):
    """Do not supply the unobserved launch variables to the latch."""
    settings={"centre":(1.,0.,0.)}
    if stress:
        for i in (-1,1):
            settings[f"offset{i}"]=(1.,i*.0001,0.)
            for p in (1,5):
                settings[f"speed{100+i*p}"]=(1+i*p/100,0.,0.)
    if wait:
        settings["before"]=(1.,0.,-1/16)
        settings["after"]=(1.,0.,1/16)
    n=len(x)
    v,r,h=(np.repeat(w,n) for w in zip(*settings.values(),strict=True))
    z=np.tile(x,(len(settings),1))
    if wait:
        z=rotate(z,h[:,None])
    left,right=split(z,.5)
    extra=[]
    if stress:
        u,w=split(x,.51)
        extra=[("unequal",u,w)]
    # Compute duplicate arms on separate inputs even when the states coincide.
    profiles_by_arm=profiles()
    flags=[]
    records={k:dict(entry=list(s)) for k,s in settings.items()}
    for name,_,_ in extra:
        records[name]=dict(entry=[1.,0.,0.])
    checks={}
    def pass_arm(name,a,state,energy,aux=()):
        count=len(aux)*n
        outcome=fly(np.vstack([state,*aux]),a,np.r_[v,np.ones(count)],np.r_[r,np.zeros(count)],energy)
        for i,k in enumerate([*settings,*[s[0] for s in extra[:len(aux)]]]):
            values=outcome["value"][i*n:(i+1)*n]
            records[k][name]=values
        if outcome["mismatch"] or max(outcome["error"],outcome["defect"])>.01:
            flags.append(["numerics",name])
        checks[name]={k:y for k,y in outcome.items() if k not in ("value","time")}
        checks[name]["time"]=outcome["time"]
    pass_arm("single",profiles_by_arm["full"],z,E0)
    pass_arm("copy",profiles_by_arm["full"],right,E0/2)
    for name,a in profiles_by_arm.items():
        lhs=name in ("full","early","narrow")
        pass_arm(name,a,left if lhs else right,E0/2,[p if lhs else q for _,p,q in extra])
    scaling=max(abs(2*b-a) for k in settings for a,b in
                zip(records[k]["single"],records[k]["full"],strict=True))
    if scaling>1.e-7:
        flags.append("scaling")
    if any(not np.allclose(records[k]["copy"],records[k]["full"],atol=1.e-8,rtol=0.)
           for k in settings):
        flags.append("duplicate")
    return dict(flags=flags,readings=records,checks=checks,scaling=scaling)
