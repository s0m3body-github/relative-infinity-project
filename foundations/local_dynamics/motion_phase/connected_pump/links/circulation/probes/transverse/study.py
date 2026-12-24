"""Frozen diagonal geometry and signed displacement readouts. No fitted inputs."""
import itertools
import json
from pathlib import Path
import sys
import unittest
import numpy as np
import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from ..... import pump, trials
from .. import environment
from . import model

WIDTH=8
# z and x samples in real space, kz and kx counts, wave steps/ms, local CFL, direction, energy shift.
TIERS={
    "base":    (18,12,24,8,1024,.32,1,0.,"spectral"),
    "surface": (24,16,24,1,1024,.32,1,0.,"spectral"),
    "basis":   (24,18,24,8,1024,.32,1,0.,"spectral"),
    "half":    (18,12,24,8,2048,.32,1,0.,"spectral"),
    "many":    (18,12,48,16,1024,.32,1,0.,"spectral"),
    "match":   (20,12,12,8,1024,.32,1,0.,"matched"),
    "tight":   (20,12,12,8,2048,.16,1,0.,"matched"),
    "offset":  (20,12,12,8,2048,.16,1,10.,"matched"),
    "dense":   (32,16,12,8,1536,.20,1,0.,"matched"),
    "denser":  (48,24,12,8,2048,.20,1,0.,"matched"),
    "back":    (20,12,12,8,2048,.16,-1,0.,"matched"),
    "four":    (24,16,24,8,1024,.24,1,"mean","matched"),
    "eight":   (24,16,24,8,1024,.24,1,"mean","matched"),
    "twelve":  (24,16,24,8,1024,.24,1,"mean","matched"),
    "time12":  (24,16,24,8,2048,.12,1,"mean","matched"),
    "zero12":  (24,16,24,8,1024,.24,1,0.,"matched"),
    "wide12":  (32,20,24,8,1536,.24,1,"mean","matched")
}
RADII=dict(four=2,eight=4,twelve=6,time12=6,zero12=6,wide12=6)
# Fig S8a transverse blue diamonds. Pixel centres and visible top of each vertical bar.
# Lower ends near -2 d can be clipped. The upper half is used throughout.
SIDE=((463,402),(449,386),(477,426),(419,383),(401,377),
      (462,396),(403,317),(398,357),(451,429),(393,328))


def points(level):
    _,_,nz,nx,*_=TIERS[level]
    return np.array(list(itertools.product(pump.phases(nz),pump.phases(nx))))


def inputs(drive):
    if drive=="forward":
        return 50.,10,20.,30.
    if drive=="sliding":
        return 50.,6,0.,40.
    return float(drive),2,30.,30.


def read(drive,y):
    if len(y)!=inputs(drive)[1]:
        raise ValueError("wrong exposure")
    return trials.fitted(np.array(y[:6])) if drive in pump.READINGS else float(y[-1]/2)


def side_scores(values):
    scale=12/(425.7-70.6)
    return [dict(observed=(425.7-y)*scale,width=(y-top)*scale,signed=p-(425.7-y)*scale,
                 plotted_errors=(p-(425.7-y)*scale)/((y-top)*scale))
            for p,(y,top) in zip(values,SIDE,strict=True)]


def run(drive,level,geometry,block):
    n,h,nz,nx,per,limit,sign,offset,law=TIERS[level]
    ms,cycles,s,l=inputs(drive)
    start=int(block)*WIDTH
    ks=points(level)[start:start+WIDTH]
    if len(ks)!=WIDTH:
        raise ValueError("missing momenta")
    radius=RADII.get(level,1)
    if offset=="mean":
        if geometry!="full":
            raise ValueError("reference potential")
        offset=(35.+s+l)/2
    rows=[model.evolve(n,h,k,r,geometry,s,l,ms,cycles,per,limit,sign,offset,law,radius) for k,r in ks]
    return dict(drive=drive,level=level,geometry=geometry,block=block,ks=ks.tolist(),
                config=TIERS[level],drive_inputs=inputs(drive),radius=radius,offset=offset,rows=rows)


def reduce(drive,level,rows):
    n,h,nz,nx,per,limit,sign,offset,law=TIERS[level]
    if len(rows)!=nz*nx:
        raise ValueError("momentum count")
    result=dict(initial_side=float(np.mean([r["start_side"] for r in rows])),
                minimum_quarter_gap=min(r["quarter_gap"] for r in rows),
                projection=float(np.mean([r["eta"] for r in rows])))
    if law=="matched":
        result["map_rms"]=float(np.sqrt(np.mean([r["map_error"]**2 for r in rows])))
    methods=("local","wave") if law=="matched" else ("wave",)
    for m in methods:
        q=[r[m] for r in rows]
        pos=np.array([v["position"] for v in q])
        avg=pos.mean(0)
        z,x=avg.T
        signal=read(drive,z)
        dist=np.array([read(drive,a[:,0]) for a in pos]).reshape(nz,nx)
        decimated=[float(dist[i::2,j::2].mean()) for i in range(2) for j in range(min(nx,2))]
        side=np.mean([v["side"] for v in q],axis=0)
        rec=dict(forward=signal,transverse=read(drive,x),positions=avg.tolist(),
                 side=side.tolist(),side_excess=float(np.max(side)-result["initial_side"]),
                 excited=np.mean([v["excited"] for v in q],axis=0).tolist(),
                 work=float(np.mean([v["work"] for v in q])),
                 energy_error=max(v["energy_error"] for v in q),
                 action_error=max(v["norm_error"] for v in q),
                 shifted_subgrids=decimated,shift_spread=max(abs(d-signal) for d in decimated))
        if sign>0 and offset in (0.,"mean"):
            rec["measurement"]=environment.measured(drive,signal)
            if drive=="forward":
                rec["conditional_S8a"]=side_scores(x)
        result[m]=rec
    if law=="matched":
        result["local_minus_wave"]={k:result["local"][k]-result["wave"][k]
                                    for k in ("forward","transverse","side_excess","work")}
    return result


def score(name):
    from . import test_protocol
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_protocol)).wasSuccessful():
        raise AssertionError("protocol")
    entries,hashes=parents(name)
    grid=json.loads((Path(rip_queue.__file__).parent/"studies"/(name+".json")).read_text())["stages"][0]["grid"]
    data={}
    for p,files in entries:
        x=files["sector.json"]
        key=tuple(p[k] for k in ("drive","level","geometry","block"))
        d,l,g,b=key
        if key in data or any(p[k]!=x[k] for k in p) or tuple(x["config"])!=TIERS[l] or tuple(x["drive_inputs"])!=inputs(d) or x["radius"]!=RADII.get(l,1):
            raise ValueError("mismatched sector")
        np.testing.assert_allclose(x["ks"],points(l)[int(b)*WIDTH:(int(b)+1)*WIDTH],rtol=0.,atol=1.e-14)
        if len(x["rows"])!=WIDTH:
            raise ValueError("missing momentum")
        data[key]=x["rows"]
    axes=[grid[k] for k in ("drive","level","geometry","block")]
    if set(data)!=set(itertools.product(*axes)):
        raise ValueError("grid coverage")
    out={}
    for d,l,g in itertools.product(*axes[:3]):
        q=[row for i in range(len(axes[3])) for row in data[d,l,g,str(i)]]
        out.setdefault(g,{}).setdefault(l,{})[d]=reduce(d,l,q)
    return dict(inputs=hashes,rows=out)


if __name__=="__main__":
    if sys.argv[1]=="run":
        evidence("sector",run(*sys.argv[2:]))
    else:
        evidence("summary",score(sys.argv[2]))
    verdict("diagnostic")
