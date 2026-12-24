"""An integer number of pump cycles, one possible intensity step, then the same winding."""
import sys
import time

import numpy as np
from scipy import fft

from rip_queue.science import evidence, verdict
from ... import paired
from .... import study as s, dynamics as c
from ..series.measurement import CASES


OFFSETS=(-3,0,3)
PANELS={
    "early":("2.5","5","15"), "curve":("10","20","30","40","50","60"),
    "slopes":("forward","sliding"),
    "fine":("5","15"),"clock":("5","15"),"space":("5","15"),"mirror":("5","15"),
}
REFINE={"fine":"finehalf","clock":"finequarter","space":"finest"}


def policies():
    margin=np.array([.25,.5,.25])
    cycle=np.array([[0,1,0],[0,1,1],[1,0,0.]])/4.
    return dict(nominal=np.diag([0.,1.,0.]),fixed=np.diag(margin),
                redraw=np.outer(margin,margin),opposite=np.diag(margin)[:,::-1],
                cycle=cycle,reverse=cycle.T,undirected=(cycle+cycle.T)/2)


def settings(panel,d):
    if d not in PANELS[panel]:
        raise ValueError("unplanned speed")
    base=REFINE.get(panel,CASES[d][0])
    q=paired.config(d,base)
    if panel=="mirror":
        q["sign"]=-1
    return q


def split(g,ends,e,u,duration,n,method,rate,sign,steps):
    # The potential is periodic in the drive phase. At an integer winding the
    # next segment starts at phase zero without reinitializing the cloud.
    local=method=="local"
    if n not in (1,3) or steps%40 or not ends:
        raise ValueError("midpoint or clock")
    frame=list(range(1,n+1))
    first=c.evolve(g,e,u,duration,frame,method,rate,sign,
                   locked=steps,capture=True,keep_pair=local)
    mid=first["states"][-1]
    psi=fft.ifft(mid,axis=1,norm="ortho")
    probability=abs(psi)**2
    probability/=probability.sum(axis=(0,1))
    out={}
    for end,h in ends.items():
        if (h.offset!=g.offset or h.s!=g.s or h.k!=g.k or h.h!=g.h or
                h.p!=g.p or h.r!=g.r or h.n!=g.n):
            raise ValueError("only long depth may change")
        second=c.evolve(h,e,mid,duration,frame,method,rate,sign,
                        locked=steps,capture=True,initial_pair=first.get("pair"))
        np.testing.assert_allclose(second["states"][0],mid,atol=1.e-11,rtol=0.)
        # Sudden external work in recoil units. Do not equate this with the
        # energy delivered by the continuous phase drive during the two halves.
        work=np.einsum("ijk,ij->k",probability,c.potential(h,0.)-c.potential(g,0.))
        if np.max(abs(work))>abs(h.l-g.l)+1e-10:
            raise ArithmeticError("work outside potential step")
        out[end]=dict(phase=list(range(2*n+1)),steps=steps,work=work,
                      error=max(first["error"],second["error"]),
                      **{k:np.concatenate([first[k],second[k][1:]],axis=0)
                         for k in ("density","states","centres","side")})
    return out


def grids(panel,d,start,twist,duration=None):
    q=settings(panel,d)
    if duration is not None:
        q["duration"]=duration
    def grid(i,offset):
        return s.build(dict(q,l=q["l"]*(1+i/100),offset=offset),float(twist)*np.pi,"main")
    ref=grid(start,None)
    common=grid(0,None).offset
    grids={name:{i:grid(i,off) for i in OFFSETS} for name,off in
           (("local",common),("zero",0.0))}
    grids["wave"]=grids["local"]
    # One stable local step for every depth and both choices of origin.
    def local_steps(g):
        return 40*int(np.ceil((q["duration"]*c.model.pump.RATE*g.bound/q["local"])/40))
    nlocal=max(local_steps(g) for group in grids.values() for g in group.values())
    nwave=40*int(np.ceil(q["duration"]*q["wave"]/40))
    return q,ref,grids,dict(local=nlocal,zero=nlocal,wave=nwave),local_steps(ref)


def run(panel,drive,start,mode,twist,block,pilot=False):
    begin=time.monotonic()
    initial=int(start)
    q,ref,branches,clock,native=grids(panel,drive,initial,twist,.10 if pilot else None)
    E,U,meta=c.prepare(ref,s.KEEP+3,s.COUNT)
    lo,hi=s.divide(E,s.WIDTH)[int(block)]
    if hi>U.shape[2]:
        raise ArithmeticError("lost eigenstates")
    n=(len(s.samples(drive))-1)//2
    if mode=="pair":
        methods=["wave","local"]+(["zero"] if drive in ("5","15") else [])
    else:
        if panel!="slopes" or mode not in ("wave","local"):
            raise ValueError("unexpected method")
        methods=[mode]
    parts={}
    telemetry={"prepare":time.monotonic()-begin}
    for law in methods:
        t=time.monotonic()
        method="local" if law=="zero" else law
        g=branches[law][initial]
        energies=E[lo:hi]+(g.offset-ref.offset)
        # Diagonal paths from previous pixel records can be used if the wave
        # differs by only a global phase, or if both local clocks coincide.
        reuse=(not pilot and panel!="mirror" and (law=="wave" or
               (law=="local" and clock[law]==native and g.offset==ref.offset)))
        targets={j:v for j,v in branches[law].items() if not (reuse and j==initial)}
        values=split(g,targets,energies,U[:,:,lo:hi],q["duration"],n,
                     method,q[method],q["sign"],clock[law])
        records={}
        for j,y in values.items():
            row=paired.pack(drive,panel,law,twist,block,g,E,meta,lo,hi,q,y,range(2*n+1))
            row.update(work=y["work"].tolist(),end_depth=targets[j].l,
                       reference=g.offset,source=start,finish=str(j))
            records[str(j)]=row
        parts[law]=records
        telemetry[law]=time.monotonic()-t
    return dict(panel=panel,drive=drive,start=start,mode=mode,twist=twist,block=block,
                pilot=pilot,parts=parts,seconds=telemetry,steps=clock)


if __name__=="__main__":
    pilot=sys.argv[1]=="pilot"
    row=run(*sys.argv[2:],pilot=pilot)
    if pilot:
        # Keep a small pilot receipt, including the neutral branch.
        row["parts"]={k:{j:dict(work=v["work"],error=v["error"],steps=v["steps"])
                         for j,v in items.items()} for k,items in row["parts"].items()}
    evidence("exposure",row)
    verdict("diagnostic")
