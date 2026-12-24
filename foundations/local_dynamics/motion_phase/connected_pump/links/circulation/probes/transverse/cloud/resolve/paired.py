"""Common initial states and times, with per-state comparisons before any averaging."""
import sys
import time
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from .. import dynamics as c, study as s


BEAM={f"{series}{percent:+d}":(base,percent)
      for series,base,points in (("depth","finehalf",(-2,-1,1,2)),
                                 ("clock","finequarter",(-3,-1,1,3)),
                                 ("space","finest",(-3,-1,1,3)))
      for percent in points}


def config(d,level):
    if level in ("slow-3","slow+3"):
        if d in ("forward","sliding"):
            base="transfer"
        elif d in ("2.5","5","15"):
            base="half"
        elif d in ("10","20","30","40","50","60"):
            base="dense"
        else:
            raise ValueError("unplanned speed")
        q=config(d,base)
        q["l"]*=.97 if level=="slow-3" else 1.03
        return q
    if level in BEAM:
        if d not in ("5","15"):
            raise ValueError("unplanned exposure")
        base,percent=BEAM[level]
        q=config(d,base)
        q["l"]*=1+percent/100.
        return q
    q=s.config(d,"main")
    if level in ("outer","far","outertime","outerfine"):
        if d not in ("weak","strong"):
            raise ValueError("trap")
        q["r"]+=16 if level=="far" else 8
    elif level not in ("half","quarter","finehalf","finequarter","axial","lateral","finest",
                       "lower","higher","rescaled","mirror","transfer","dense","transferfine"):
        raise ValueError(level)
    if level in ("finehalf","finequarter","lower","higher","rescaled","outerfine","transferfine"):
        q.update(n=20,h=14,p=6)
    if level=="axial":
        q.update(n=24,h=14,p=6)
    if level=="lateral":
        q.update(n=20,h=18,p=6)
    if level=="finest":
        q.update(n=24,h=18,p=6)
    if level in ("lower","higher"):
        q["l"]*=.97 if level=="lower" else 1.03
    if level=="mirror":
        q["sign"]=-1
    mult=4 if level in ("quarter","finequarter") else 2
    if level in ("outer","far","outerfine","transferfine"):
        mult=1
    q.update(local=.3/mult,wave=768*mult)
    return q


def compare(u,v):
    # Compare normalized rays, ignoring a common phase per thermally mixed mode.
    a=u.reshape(-1,u.shape[-1])
    b=v.reshape(-1,v.shape[-1])
    def normal(t):
        return t/np.linalg.norm(t,axis=0)
    a,b=normal(a),normal(b)
    loss=1-abs(np.sum(a.conj()*b,axis=0))**2
    p=abs(a.reshape(u.shape))**2
    q=abs(b.reshape(v.shape))**2
    return dict(loss=np.maximum(0.,loss),z_tv=.5*np.sum(abs((p-q).sum(axis=1)),axis=0))


def pack(d,level,law,k,j,g,E,meta,lo,hi,q,y,take):
    density=y["density"][take]
    profiles={}
    for name,shift,broad in (("normal",0.,False),("left",-.35,False),("right",.35,False),("broad",0.,True)):
        plane=density.transpose(0,2,1).reshape(-1,len(g.z))
        frame=s.camera.project(g.z,plane,3.,shift,as_sigma=broad)
        profiles[name]=np.asarray(frame["counts"]).reshape(len(density),hi-lo,-1).tolist()
    return dict(drive=d,level=level,law=law,twist=k,block=j,config=q,E=E.tolist(),
                interval=[lo,hi],info=meta,profiles=profiles,depth=g.l,mass=density.sum(1).tolist(),
                edge=density[:,abs(g.z)>g.r-2].sum(1).tolist(),
                first=np.einsum("tzj,z->tj",density,g.z).tolist(),
                action=np.asarray(y["centres"])[take].tolist(),side=np.asarray(y["side"])[take].tolist(),
                phase=np.asarray(y["phase"])[take].tolist(),error=y["error"],steps=y["steps"])


def run(d,level,mode,k,j,*,pilot=False):
    started=time.monotonic()
    q=config(d,level)
    g=s.build(q,float(k)*np.pi,"projected" if level=="rescaled" else "main")
    E,U,meta=c.prepare(g,s.KEEP+3,s.COUNT)
    lo,hi=s.divide(E,s.WIDTH)[int(j)]
    if hi>U.shape[2]:
        raise ArithmeticError("degenerate block")
    paired=mode=="pair"
    frames=s.samples(d)
    if paired and (d in s.EXTRAS or len(frames)!=3):
        raise ValueError("two-cycle state test")
    ends=[i/4 for i in range(1,9)] if paired else frames[1:]
    take=[0,4,8] if paired else list(range(len(frames)))
    duration=.1 if pilot else q["duration"]
    e,u=E[lo:hi],U[:,:,lo:hi]
    init=time.monotonic()-started
    results={}
    timing={}
    states={}
    extra={}
    check_origin=level in ("half","quarter","finehalf","finequarter") or (
        level in BEAM and abs(BEAM[level][1])==1)
    laws=("wave","local","zero") if paired and check_origin else (
          ("wave","local") if paired else (mode,))
    for law in laws:
        t=time.monotonic()
        zero=law=="zero"
        grid=g
        if zero:
            grid=s.build(dict(q,offset=0.),float(k)*np.pi,"main")
        method="local" if zero else law
        y=c.evolve(grid,e-g.offset if zero else e,u,duration,ends,method,q[method],q["sign"],
                   locked=results["local"]["steps"] if zero else None,capture=paired)
        timing[law]=time.monotonic()-t
        results[law]=pack(d,level,law,k,j,g,E,meta,lo,hi,q,y,take)
        if paired:
            states[law]=y.pop("states")
            extra["side_"+law]=np.asarray(y["side"]).tolist()
            extra["centre_"+law]=np.asarray(y["centres"]).tolist()
            if y["phase"]!=[0.,*ends]:
                raise ValueError("unmatched phase")
            if law!="wave":
                left=states["local"] if zero else states["wave"]
                comp=[compare(a,b) for a,b in zip(left,states[law],strict=True)]
                for name in comp[0]:
                    extra[name+"_"+law]=[v[name].tolist() for v in comp]
    return dict(drive=d,level=level,mode=mode,twist=k,block=j,parts=results,extra=extra,
                phase=[0.,*ends],init_s=init,timing=timing,pilot=pilot)


def checks():
    from . import test_resolution
    from .. import test_cloud,test_detector
    tests=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
                             for m in (test_resolution,test_cloud,test_detector))
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise AssertionError("checks")


if __name__=="__main__":
    if sys.argv[1]=="pilot":
        checks()
        d,l,m={"clock":("15","finequarter","pair"),"walls":("strong","far","local"),
               "image":("weak","outer","wave"),"grid":("5","finest","pair"),
               "depth":("15","rescaled","pair")}[sys.argv[2]]
        row=run(d,l,m,"0.5","0",pilot=True)
        evidence("pilot",dict(drive=d,level=l,mode=m,timing=row["timing"],init_s=row["init_s"],
                              extra=row["extra"],steps={k:v["steps"] for k,v in row["parts"].items()}))
    else:
        evidence("propagation",run(*sys.argv[2:]))
    verdict("diagnostic")
