"""Separate a one-way Bragg calibration from the complete interferometer."""
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path
import gzip
import json
import sys
import unittest

import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from ... import count, pulse
from .. import record

HERE = Path(__file__).parent
FILES = ("protocol.md","test_split.py","split.py","figure32.rgb.gz")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent/k) for k in
    ("record.py","profiles_results.json","verified.json","paths_results.json")}|{
    k:sha(HERE.parent.parent/k) for k in ("pulse.py","count.py","count_results.json","figure35.json")}
RAW = json.loads((HERE.parent/"paths_results.json").read_bytes())["observations"]
TWO = json.loads((HERE.parent/"verified.json").read_bytes())["results"]["high"]
BLUR = record.p.PROFILE["blur"]
IMAGE = list(product((48,96,128,192),(0,65,130),(15,25)))
RES = {"lo":(32,192),"hi":(128,384)}
BEAM = list(product(count.WIDTHS,RES))
TESTS = ("tests","timing","phase","clocks")
GRID = dict(part=[*TESTS,*(f"ink_{x}_{y}_{z}" for x,y,z in IMAGE),
                  *(f"beam_{w}_{r}" for w,r in BEAM)])
LIFE = (55,75,95)


def span(mask):
    return int(mask.size-mask.argmax()-mask[::-1].argmax()) if mask.any() else 0


def peak(ink,offset,cut,stroke):
    nz = np.flatnonzero(ink.any(axis=1))
    top = int(nz[0])
    x = np.arange(ink.shape[1])
    flank = (x>78)&(x<269)&(abs(x-160)>57)
    base = int(np.median(ink[:,flank].argmax(axis=0)))+offset
    assert 1470<base<1945 and top<330
    height = base-top
    centre = float(np.flatnonzero(ink[top]).mean())
    # Estimate the projected width of the ridge across fractional heights.
    h = np.arange(cut,101-cut)/100.
    widths = np.array([span(ink[round(base-y*height)]) for y in h])+stroke
    half = int(widths[len(h)//2])
    unresolved = h[widths<=0].tolist()
    valid = widths>0
    assert valid.sum()>=.9*len(h) and half>0
    h,widths = h[valid],widths[valid]
    a = 2*np.sqrt(-2*np.log(h))
    slope = float(a@widths/(a@a))
    free,intercept = np.polyfit(a,widths,1)
    return (centre,dict(top=top,base=base,height=height,rms=slope,free=float(free),
                          intercept=float(intercept),half=half,unresolved=unresolved,
                          residual=float(np.mean((widths-a*slope)**2)**.5),
                          area=float(np.trapezoid(widths,h)*height) if hasattr(np,"trapezoid")
                          else float(np.trapz(widths,h)*height)))


def render(threshold,offset,band):
    data = np.frombuffer(gzip.decompress((HERE/"figure32.rgb.gz").read_bytes()),np.uint8)
    ink = data.reshape(1951,2,320,3).min(axis=3)<threshold
    left,right = ink[:,0,:],ink[:,1,::-1]
    result = {}
    for stroke in (-1,0,1):
        a,b = peak(left,offset,band,stroke),peak(right,offset,band,stroke)
        sep = 9618-a[0]-b[0]
        wide,narrow = sorted((a[1],b[1]),key=lambda item:-item["rms"])
        def ratio(k):
            return narrow[k]/wide[k]
        result[str(stroke)] = dict(width=ratio("rms"),height=ratio("height"),area=ratio("area"),
                          free=ratio("free"),half=ratio("half"),separation=sep,
                          wide_side="left" if wide is a[1] else "right",
                          rms_mm=[w["rms"]*540/sep for w in (wide,narrow)],wide=wide,narrow=narrow)
    return result["0"]|{"edges":result}


def transfer(width,resolution):
    density,steps = RES[resolution]
    size = int(max(16,8*width)*density)
    v = np.arange(-size,size+1)/density
    def P(area,w):
        a,b = pulse.pulse(v*.001,area,w,steps)
        norm = abs(a)**2+abs(b)**2
        assert np.max(abs(norm-1))<1.e-10
        return abs(b)**2/norm
    g = np.exp(-.5*(v/width)**2)*P(pi,300)
    g[[0,-1]] *= .5
    p,q = P(pi/2,30),P(pi,60)
    hi,lo = g*p*q**44,g*(1-p)
    def rms(f):
        return sqrt((f@v**2)/f.sum())
    images = {}
    for t,b in product((1.04,1.56),(0.,.1,BLUR,.36)):
        def metrics(f):
            def image(z):
                if b==0:
                    return float(np.interp(z/t,v,f))
                return float(f@np.exp(-.5*((t*v-z)/b)**2))
            peak = image(0.)
            half = brentq(lambda z:image(z)-peak/2,0,5.)
            return np.array([peak,half,sqrt((t*rms(f))**2+b*b)])
        ratios = metrics(hi)/metrics(lo)
        images[f"{t}/{b}"] = dict(zip(("peak","half","rms"),map(float,ratios)))
    return dict(peak=float(hi.max()/lo.max()),area=float(hi.sum()/lo.sum()),
                initial=float((g*p).sum()/lo.sum()),balanced=float(g@q**44/g.sum()),
                rms=rms(hi)/rms(lo),rms_mm_s=[rms(lo),rms(hi)],images=images)


def intrinsic(r,b):
    if b>=r:
        return None
    return sqrt((r*r-b*b)/(1-b*b))


def gauss(n,r,life):
    a = (r**-2-1)/44
    return exp(-(n-2)/life)*sqrt((1+a)/(1+(n-1)*a))


def thresholds():
    upper = TWO["orders"]["90"]["count_band_high"]
    return {str(L):{k:sqrt(upper*exp(88/L)/(c*d)) for k,c,d in [
                ("pair",1.,1.),("background",TWO["C2_min"],1.),
                ("floating",TWO["C2_min"],TWO["N2_min"])]} for L in LIFE}


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_split")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    if k in TESTS:
        return record.run(k)
    group,*vals = k.split("_")
    if group=="ink":
        return render(*map(int,vals))
    return transfer(float(vals[0]),vals[1])


def score():
    from rip_queue.parallel_reductions import parents
    prior = SOURCES | {"split.py":"3556b2734de376a2659080977411a28a83a25b11dcc365541b3edb872f968152",
                       "test_split.py":"4eb047b7a286603123a437bbbe4519975e2d9f879f13e9d155beaa4f9aec3d01"}
    def recheck(p):
        return p["part"] in ("ink_48_130_15","tests")
    packets,digests = parents("world-split-run",revision_group=recheck)
    rows,origins = {},{}
    for par,files in packets:
        r = files["reading.json"]
        assert par==r["parameters"]
        k = par["part"]
        if r["sources"]==SOURCES:
            origins[k] = "current"
        else:
            assert not recheck(par) and r["sources"]==prior
            origins[k] = "original"
        rows[k] = r["row"]
    assert set(rows)==set(GRID["part"])
    assert len({origins[k] for k in rows if not recheck({"part":k})})==1
    tests = {k:rows.pop(k) for k in TESTS}
    flags = [k for k,q in tests.items() if not q["ok"]]
    renders = {k:v for k,v in rows.items() if k.startswith("ink")}
    beams = {k:v for k,v in rows.items() if k.startswith("beam")}
    def band(seq):
        xs = list(seq)
        return [min(xs),max(xs)]
    all_edges = [a for v in renders.values() for a in v["edges"].values()]
    bounds = {k:band(x[k] for x in all_edges) for k in ("width","free","half","area","height")}
    if any(v["wide_side"]!="left" for v in all_edges):
        flags.append("peak direction")
    refinement = {k:max(abs(beams[f"beam_{w}_hi"][k]-beams[f"beam_{w}_lo"][k])
                              for w in count.WIDTHS) for k in ("peak","area","balanced","rms")}
    if max(refinement.values())>.001:
        flags.append("resolution")
    nominal = renders["ink_128_65_15"]
    compare = {}
    for b in (0.,.2,.4):
        r = intrinsic(nominal["width"],b)
        if r is not None:
            compare[str(b)] = dict(r=r,counts={str(L):{
                str(n):count.compare(gauss(n,r,L),RAW[str(n)]["count"]) for n in count.ORDERS}
                for L in LIFE})
    return dict(inputs=digests,sources=SOURCES,original=prior,origins=origins,
                tests=tests,flags=flags,renders=renders,beams=beams,
                nominal=nominal,ratios=bounds,refinement=refinement,observations=RAW,
                r_max=thresholds(),comparison=compare)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
