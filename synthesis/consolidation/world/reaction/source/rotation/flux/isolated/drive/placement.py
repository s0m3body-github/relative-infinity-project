"""Midpoint sampling of externally applied shear with the original 62-link propagation."""
from fractions import Fraction as F
import json
from math import prod,tau
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import smooth as d

s,p = d.s,d.p
HERE = d.HERE
RECIPE = HERE.parents[8]/"rip_queue/recipes/world-drive-placement-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("checks.json","leading_results.json","smooth_results.json","direct_results.json",
         "test_placement.py","placement.py","placement.md")
SOURCES = {**d.SOURCES,**{k:sha(HERE/k) for k in FILES},"placement_recipe":sha(RECIPE)}
OLD = json.loads((HERE/"smooth_results.json").read_bytes())
LEADING = json.loads((HERE/"leading_results.json").read_bytes())


def taps(sites):
    points = range(1-sites//2,1+sites//2)
    return {i:prod((F(1,2)-j)/(i-j) for j in points if j!=i) for i in points}


def shift(f,sites):
    a = taps(sites)
    for axis in (0,1):
        f = sum(float(v)*np.roll(f,-j,axis) for j,v in a.items())
    return f


def pattern(m,n,w,shape):
    # Direct axial stresses before any cubic averaging. The two diagonal entries
    # carry opposite signs and the two shear entries have equal signs.
    f = s.t.density(m,w*m/n,shape)
    group = s.groups(m)
    a = 4*np.sin(np.arange(m)*np.pi/m)**2
    x,y,z = np.ix_(a,a,a[:m//2+1])
    total = x+y+z
    u,v,z = [n*n*j*p.links.factor(j,total,s.c.ALPHA)**2 for j in (x,y,z)]
    lam = u+v+z
    def weight(field,factor):
        q = abs(np.fft.rfftn(field))**2
        return tau*(n/m)**3*s.bin_sum(group,q*factor)
    out = {0:weight(f,(u-v)**2/4+lam*z)}
    for sites in (2,4,6,8):
        out[sites] = weight(shift(f,sites),u*v+lam*z)
    return out


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_placement")
        z = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    site,step = key.split("-")
    n = int(site)
    dt = 1/(n*s.c.TIMES[step])
    profiles = d.profiles(n,step)
    count = 2*len(profiles["8"])-1
    r = p.radius(n,16)
    stencil = p.links.stencil(s.c.ALPHA)
    h = p.pulse(count,0,r,np.array(list(stencil)),np.array(list(stencil.values()))*(n*dt)**2)
    short = p.transform(h,r)
    del h
    rows,errors = {},{}
    checks = 0
    def verify(tag,value):
        errors[tag] = max(errors.get(tag,0.),float(value))
    for w in (16,32):
        if 2*w>n:
            continue
        for shape in ("sphere","product"):
            weights = pattern(2*r,n,w,shape)
            response = {k:dt**2*(short@v) for k,v in weights.items()}
            for sites,pl in ((2,"pair"),(4,"four"),(6,"six"),(8,"eight")):
                name = f"{key}-{w}-{shape}-{pl}"
                P = np.stack((response[0],response[sites]))
                if sites<=4 and shape=="sphere" and (2*n)%w==0 and str(2*n//w) in d.EXACT["rows"]:
                    ref = d.EXACT["rows"][str(2*n//w)][pl][step]
                    observed = (P[0,1:3]-P[1,1:3])/(tau*n**5)
                    verify("algebraic",s.l.peak(observed-ref["value"])/ref["scale"])
                cases = {}
                for tag,f in profiles.items():
                    row = d.line(d.convolve(f,P),dt)
                    if min(row[:2])<=0. or not np.isfinite(row).all():
                        raise ArithmeticError("work")
                    if name in OLD["rows"]:
                        checks += 1
                        verify("archive",s.l.peak(np.array(row)-OLD["rows"][name][tag]))
                    cases[tag] = row
                rows[name] = cases
    return dict(rows=rows,errors=errors,checks=checks)


def score():
    data,ids = collect("world-drive-placement-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not LEADING["flags"] else ["tests"]
    maximum,rows,predictions,orders = {},{},{},{}
    direct = 0
    for part in GRID["part"][1:]:
        z = data[part,]["row"]
        direct += z["checks"]
        for k,v in z["errors"].items():
            maximum[k] = max(maximum.get(k,0.),v)
            if not np.isfinite(v) or v>d.TOL:
                flags.append([part,k,v])
        for name,cases in z["rows"].items():
            if name in rows:
                raise ValueError(name)
            rows[name] = cases
    if direct!=3*len(OLD["rows"]) or set(OLD["rows"])-set(rows):
        flags.append("missing controls")
    missed,flips = [],[]
    for name,cases in rows.items():
        n,step,w,shape,pl = name.split("-")
        fine = rows.get(str(int(n)*2)+"-"+name.split("-",1)[1])
        for tag,row in cases.items():
            label = name+"-"+tag
            if fine is not None:
                a,b = row[-1],fine[tag][-1]
                if a*b<0:
                    flips.append(label)
                if min(abs(a),abs(b))>d.TOL:
                    orders[label] = float(np.log2(abs(a/b)))
            if shape=="sphere" and pl in ("six","eight") and tag!="spike":
                coef = LEADING["factors"][w+"-"+tag][-1]
                expected = sum(coef[2:])/int(n)**4
                predictions[label] = [row[-1],expected,row[-1]/expected]
                if n=="512" and step in ("clock","half") and row[-1]>=0:
                    missed.append(label)
    cut = {k:v for k,v in predictions.items() if k.startswith("512-")}
    if len(cut)!=16:
        flags.append("missing predictions")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,direct=direct,
                columns=d.COLUMNS,missed=missed,cut=cut,flips=flips,predictions=predictions,
                orders=orders,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>d.TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
