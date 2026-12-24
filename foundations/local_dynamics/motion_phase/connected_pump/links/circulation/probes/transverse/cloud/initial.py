"""Stationary image control. Exercise the full mode reassembly and camera without any pump."""
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from . import study as s, review


def fixed(drive):
    q=s.config(drive,"main")
    g=s.build(q,-np.pi/2,"main")
    E,U,meta=s.c.prepare(g,s.KEEP+3,s.COUNT)
    pieces={}
    times=s.samples(drive)
    for block,(a,b) in enumerate(s.divide(E,s.WIDTH)):
        psi=U[:,:,a:b]
        shape=abs(psi)**2
        y=shape.sum(1)
        n=b-a
        edge=y[abs(g.z)>g.r-2].sum(0)
        side=1-np.sum(abs(np.einsum("ijk,j->ik",psi,g.mode))**2,axis=0)
        profiles={}
        for name,shift,broad in (("normal",0.,False),("left",-.35,False),
                                 ("right",.35,False),("broad",0.,True)):
            plane=s.camera.project(g.z,np.tile(y.T,(len(times),1)),3.,shift,as_sigma=broad)
            profiles[name]=np.asarray(plane["counts"]).reshape(len(times),n,-1).tolist()
        def copy(v):
            return np.tile(v,(len(times),1)).tolist()
        pieces["-0.5",str(block)]=dict(config=q,E=E.tolist(),interval=[a,b],law="wave",block=str(block),
            profiles=profiles,first=copy(g.z@y),mass=copy(y.sum(0)),edge=copy(edge),side=copy(side),
            action=copy(g.z@y),info=meta,phase=times,depth=g.l,steps=0,error=0.)
    packet=s.combine(drive,"main","wave",["-0.5"],pieces)
    if any(max(abs(y) for y in v["image"])>1.e-6 for v in packet["cases"].values()):
        raise ArithmeticError("stationary image moved")
    return packet


if __name__=="__main__":
    s.checks()
    # Exercise transfer and trajectory scoring with stationary controls. Discard these scores.
    by={}
    for drive in ("15","forward","sliding","weak","strong","trace"):
        by[drive]=fixed(drive)
    out={d:{"wave":by.get(d,by["15"]),"local":by.get(d,by["15"])} for d in review.DRIVES}
    for d in review.DRIVES:
        if d not in by:
            import copy
            out[d]=copy.deepcopy(out[d])
            for v in out[d]["wave"]["cases"].values():
                v["score"]=v["raw_score"]=s.measure(d,v["image"][-1]/2)
    review.scores({"main":out})
    review.trajectories({"main":{k:{"local":v,"wave":v} for k,v in by.items()}})
    evidence("initial",dict(recoil_per_ms=s.pump.RATE,interval_ms=50/s.pump.RATE,
            controls={d:{p:{k:v[k] for k in ("width","width_ok","tail","max_edge")}
                         for p,v in packet["cases"].items()} for d,packet in by.items()}))
    verdict("diagnostic")
