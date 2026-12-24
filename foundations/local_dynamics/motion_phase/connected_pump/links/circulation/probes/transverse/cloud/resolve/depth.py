"""Infer the depth convention of S7b from its two colour fields, independent of transport."""
import gzip
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.spatial import cKDTree
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .test_resolution import Resolution
from .. import study


def coefficients(x,y,v,px,py,sign):
    # PDF height increases down the page. z-x thus has the y+x harmonic.
    t=2*np.pi*x/px
    s=2*np.pi*y/py
    cols=[np.ones_like(t)]
    for phase in (2*s,t,s+sign*t):
        cols.extend((np.cos(phase),np.sin(phase)))
    X=np.stack(cols,axis=1)
    b=np.linalg.lstsq(X,v,rcond=None)[0]
    pairs=b[1:].reshape(3,2)
    return dict(depths=(2*np.linalg.norm(pairs,axis=1)).tolist(),
                phases=np.arctan2(pairs[:,1],pairs[:,0]).tolist(),mean=float(b[0]),
                rms=float(np.mean((v-X@b)**2)**.5))


def panel(im,lower):
    start=790 if lower else 101
    y,x=np.mgrid[start+16:start+494:2,67:550:2]
    rgb=im[y,x].astype(float)
    ref=np.arange(823,1274) if lower else np.arange(129,583)
    scale=np.median(im[ref,644:663],axis=1)
    errors,idx=cKDTree(scale).query(rgb)
    # Anchor to the printed -20 and -80 ticks. Exclude axes, contours and dashed ovals.
    tick=938 if lower else 197
    bottom=1295 if lower else 555
    values=-20.-60.*(ref[idx]-tick)/(bottom-tick)
    runs=[]
    for threshold in (6,15,28):
        good=(errors<=threshold)&~((rgb[:,:,0]>225)&(rgb[:,:,1]<40)&(rgb[:,:,2]<40))
        for region in ("all","left","right","top","bottom"):
            take=good & {"all":True,"left":x<307,"right":x>=307,
                         "top":y<start+254,"bottom":y>=start+254}[region]
            if take.sum()<1000:
                raise ValueError("insufficient coverage")
            xx,yy,v=x[take],y[take],values[take]
            for pitch in ((195,197,199) if region=="all" else (197,)):
                for sign in (1,-1):
                    fit=coefficients(xx,yy,v,pitch,pitch,sign)
                    vs,vx,vl=fit["depths"]
                    runs.append(dict(threshold=threshold,region=region,pitch=pitch,sign=sign,
                                     pixels=int(take.sum()),from_x=vl*35/vx,from_z=vl*20/vs,**fit))
    return runs


def analyze():
    path=Path(__file__).with_name("s7b.ppm.gz")
    with gzip.open(path) as f:
        if [f.readline().strip() for _ in range(3)]!=[b"P6",b"782 1322",b"255"]:
            raise ValueError("wrong image")
        a=np.frombuffer(f.read(),np.uint8).reshape(1322,782,3)
    q=study.config("15","main")
    ref=study.build(q,0.,"projected").l
    out={}
    for title,lower in (("zero",False),("half",True)):
        rows=panel(a,lower)
        # A reversed x convention leaves axial measurements unchanged. Infer the
        # orientation by residual alone, before comparing either candidate depth.
        pair=[r for r in rows if r["pitch"]==197 and r["region"]=="all" and r["threshold"]==15]
        best,other=sorted(pair,key=lambda r:r["rms"])
        if best["rms"]>2. or other["rms"]<4*best["rms"]:
            raise ValueError("ambiguous diagonal orientation")
        fits=[r for r in rows if r["sign"]==best["sign"]]
        if any(r["rms"]>3. for r in fits):
            raise ValueError("field mismatch")
        main=next(r for r in fits if r["pitch"]==197 and r["region"]=="all" and r["threshold"]==15)
        shifts=[v for r in fits for v in (r["depths"][2],r["from_x"],r["from_z"])]
        out[title]=dict(main=main,opposite=other,envelope=[min(shifts),max(shifts)],
                         all_closer_to_direct=bool(all(abs(v-30)<abs(v-ref) for v in shifts)),runs=rows)
    return dict(source=sha(path),quoted=30.,rescaled=ref,panels=out)


if __name__=="__main__":
    if not unittest.TextTestRunner().run(Resolution("test_map")).wasSuccessful():
        raise AssertionError("harmonics")
    evidence("depth",analyze())
    verdict("diagnostic")
