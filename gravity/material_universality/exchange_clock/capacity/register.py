"""What if a finite environment records spin or direction during a quantum walk?"""
from itertools import product
import sys
import unittest
import numpy as np
from rip_queue.science import evidence,verdict
from foundations.local_dynamics.motion_phase import study as s

KINDS=("direction","spin")
COIN=s.rotation(np.pi/4)
ROWS=s.read("karski.csv")


def signs(mask,kind):
    # Each new block has one fresh two-level record. Tracing it out is the
    # equal mixture over the two eigenvalues of its rotation generator.
    blocks=np.cumsum([0]+[(mask>>j)&1 for j in range(5)])
    env=np.array(list(product((-1,1),repeat=int(blocks[-1])+1)))
    axis=(-1)**np.arange(6) if kind=="direction" else np.ones(6)
    return env[:,blocks]*axis


def turn(x,t):
    return x*np.exp(1j*t[:,None,None]*np.array([1.,-1.])/2)


def shift(x,d):
    return np.stack((np.roll(x[:,:,0],d,axis=1),np.roll(x[:,:,1],-d,axis=1)),axis=2)


def state(z,t,prep):
    x=np.zeros((len(z),25,2),complex)
    x[:,12]=np.array(prep)/np.linalg.norm(prep)
    for j in range(6):
        x=shift(turn(x@COIN.T,z[:,j]*t),(-1)**j)
    return x


def undo(x,z,t,same):
    if not same:
        x=np.repeat(x,len(z),axis=0)
        z=np.tile(z,(len(z),1))
    for j in reversed(range(6)):
        x=turn(shift(x,-(-1)**j),-z[:,j]*t)@COIN
    return x


def hist(x,axis=None):
    if axis is None:return (abs(x)**2).sum(axis=2).mean(axis=0)
    return (abs(x@(np.conj(axis)/np.linalg.norm(axis)))**2).mean(axis=0)


def compare(panel,p):
    return [dict(site=int(r["site"]),observed=float(r["observed"]),
                 se=float(r["se"]) if r["se"] else None,
                 predicted=float(p[12+2*int(r["site"])]),
                 residual=float(p[12+2*int(r["site"])]-float(r["observed"])))
            for r in ROWS if r["panel"]==panel]


def rms(rows):return float(np.sqrt(np.mean([r["residual"]**2 for r in rows])))


def trial(mask,kind):
    z=signs(mask,kind)
    def loss(t):return rms(compare("1D",hist(state(z,t,(1,1j)))))
    grid=np.linspace(0,np.pi/2,361)
    scores=np.array(list(map(loss,grid)))
    # Retain exact ties. No later panel chooses an unidentifiable angle.
    ids=np.flatnonzero(scores<=scores.min()+1.e-13)
    def forecast(t):
        a=state(z,t,(1,1j))
        panels={"fit":compare("1D",hist(a)),"spin":sum(
          (compare(panel,hist(a,axis)) for panel,axis in s.PANELS.items()),[]),
          "other":compare("1E",hist(state(z,t,(0,1)))),
          "rewind":compare("4B",hist(undo(a,z,t,True))),
          "fresh":compare("4B",hist(undo(a,z,t,False)))}
        for panel,row in zip(s.PANELS,range(0,42,7)):
            for rec in panels["spin"][row:row+7]:rec["panel"]=panel
        return dict(angle=float(t),scores={k:rms(v) for k,v in panels.items()},
                    return_probability=panels["fresh"][6]["predicted"],panels=panels)
    return dict(mask=mask,kind=kind,records=int(mask).bit_count()+1,loss=scores.tolist(),
                minimizers=ids.tolist(),forecast=forecast(grid[ids[0]]),
                last=forecast(grid[ids[-1]]) if len(ids)>1 else None)


def reduce(packets):
    todo=set(product(KINDS,range(32)))
    grid={}
    for p,f in packets:
        for a in f["register.json"]["runs"]:
            key=(a["kind"],a["mask"])
            if key not in todo or key!=(p["kind"],p["group"]+8*(key[1]//8)):
                raise ValueError("unexpected record")
            todo.remove(key)
            grid[key]=a
    if todo:raise ValueError("incomplete")
    # Scores are descriptive. All winners are frozen with the symmetric
    # position panel before inspecting tomography and inverse sequences.
    summary={}
    for kind in KINDS:
        for r in range(1,7):
            cells=[a for (g,i),a in grid.items() if g==kind and a["records"]==r]
            best=min(c["forecast"]["scores"]["fit"] for c in cells)
            selected=[c for c in cells if c["forecast"]["scores"]["fit"]<=best+1.e-13]
            summary[f"{kind}/{r}"]=[dict(mask=c["mask"],angle=c["forecast"]["angle"],
                scores=c["forecast"]["scores"],p0=c["forecast"]["return_probability"],
                ties=len(c["minimizers"])) for c in selected]
    # The long-wait panel is a different preparation.
    controls={}
    for name,t in (("unitary",0.),("which_path",np.pi/2)):
        z=signs(31,"direction")
        x=state(z,t,(1,1j))
        controls[name]=dict(symmetric=rms(compare("1D",hist(x))),wait=rms(compare("1G",hist(x))),
            spin=rms(sum((compare(k,hist(x,a)) for k,a in s.PANELS.items()),[])),
            fresh=rms(compare("4B",hist(undo(x,z,t,False)))))
    return dict(summary=summary,controls=controls,cells=list(grid.values()))


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("capacity-register")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_register
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_register)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("phase checks")
        kind,group=sys.argv[1:]
        evidence("register",dict(runs=[trial(i,kind) for i in range(int(group),32,8)]))
    verdict("diagnostic")
