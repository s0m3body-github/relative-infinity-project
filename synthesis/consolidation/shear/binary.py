"""Signed timing sensitivity to a common angular, kinetic and outgoing wave coefficient."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import axial as w

x = w.x
clock = x.clock
FILE = Path(x.__file__).with_name("spin.json")
OLD = json.loads(FILE.read_text())
GRID = dict(name=list(x.t.ARCHIVE),axis=list(x.m.AXES),layers=list(x.LAYERS))
PPM = sorted(set(range(-40000,40001,1000))|set(range(-2424,2425,12))|set(range(-220,221)))
MODES = ("common","angular")
BRANCHES = ("reference","alternate","first","dressed","exponential")


def archive():
    return dict(**w.archive(),prior_timing=sha(FILE),binary=sha(Path(__file__)))


def inertias(name,axis,n,s):
    records = [w.rotate(x.interior(name,axis,float(target)),axis,n,s*s) for target in x.MASS]
    values = np.array([r[0] for r in records])
    def scale(u):
        return 2*(u-x.MASS[0])/(x.MASS[-1]-x.MASS[0])-1
    poly = np.polynomial.chebyshev.chebfit(scale(x.MASS[::2]),values[::2],4)
    def table(mass):
        if float(np.min(mass))<x.MASS[0] or float(np.max(mass))>x.MASS[-1]:
            raise ValueError("outside mass interpolation")
        return np.polynomial.chebyshev.chebval(scale(mass),poly[:,:,None],tensor=False)
    error = float(np.max(abs(table(x.MASS[1::2])-values[1::2].T)))
    return table,dict(error=error,work=max(float(max(r[2])) for r in records),
                      central=values[4].tolist())


def project(branch,table,s,mode,legacy=False):
    a,p = clock.transfer.corners()
    if legacy:
        if len(s)!=1 or s[0]!=1:
            raise ValueError("original calibration is a separate control")
    else:
        # Keep five binary quantities. Current follows the new response,
        # geodetic transport follows the fixed stationary branch.
        idx = list(range(0,128,4))+[128]
        a = a[idx]
        p = {k:v[idx] for k,v in p.items()}
        p.update(current=1/s[:,None]**2,transport=1.)
    a = np.broadcast_to(a,(len(s),len(a)))
    I = 1.28
    for _ in range(8):
        q = clock.orbit(I,branch,a,**p)
        update = table(q["mass_a"])
        error = float(np.max(abs(update-I)))
        if error<1.e-11:
            break
        I = update
    else:
        raise ArithmeticError("inertia and pulse mass")
    if mode=="common":
        q["quadrupole"] = q["quadrupole"]*s[:,None]
        q["decay"] = q["quadrupole"]+q["loss"]
    elif mode!="angular":
        raise ValueError("unknown coupling")
    z = clock.o.signed(q,np)
    lo,hi = clock.limits(q["theta"],1,clock.PADDING)
    common = np.logical_and.reduce([abs(z[k])<=2+1.e-7 for k in clock.o.MAIN if k not in ("decay","gamma")])
    common &= (lo<=q["gamma"]) & (q["gamma"]<=hi)
    passed = common & (abs(z["decay"])<=2+1.e-7)
    alt = common & (abs(z["decay"]-.0000175/clock.o.DATA["decay"][1])<=2)
    extra = abs(z["spin_iterative"])<=2
    checks = dict(primary=passed,extra=passed&extra,corrected=alt,robust=alt&passed,
                  except_decay=common,iterative=extra)
    return dict(size=a.shape[1],error=error,
        counts={k:np.sum(v,axis=1).tolist() for k,v in checks.items()},
        nominal={k:v[:,-1].tolist() for k,v in checks.items()},
        signed={k:z[k][:,-1].tolist() for k in ("decay","spin_iterative","gamma","spin")},
        envelope={k:[np.min(z[k],axis=1).tolist(),np.max(z[k],axis=1).tolist()]
                  for k in ("decay","spin_iterative")})


def segments(grid,keep):
    out = []
    following = False
    for k,ok in zip(grid,keep,strict=True):
        if ok:
            if not following:
                out.append([int(k),int(k)])
            out[-1][1] = int(k)
        following = ok
    return out


def describe(r):
    result = {}
    ix = PPM.index(0)
    for k,v in r["counts"].items():
        result[k] = dict(any=segments(PPM,np.array(v)>0),every=segments(PPM,np.array(v)==r["size"]),
                         nominal=segments(PPM,r["nominal"][k]),unit=v[ix])
    return dict(screens=result,unit={k:v[ix] for k,v in r["signed"].items()},
                signed={str(p):{k:v[PPM.index(p)] for k,v in r["signed"].items()}
                        for p in (-1200,-120,0,120,1200)},
                ranges={k:[min(lo),max(hi)] for k,(lo,hi) in r["envelope"].items()})


def run(name,axis,layers):
    s = 1+np.asarray(PPM)*1.e-6
    table,accuracy = inertias(name,axis,int(layers),s)
    ix = PPM.index(0)
    def fixed(mass):
        return table(mass)[ix:ix+1]
    result = {}
    for branch in BRANCHES:
        baseline = project(branch,fixed,np.ones(1),"common",True)
        saved = OLD["rows"][name+"/stress"]["timing"][branch]
        control = {k:baseline["counts"][key][0] for k,key in
                   (("joint95","primary"),("tight","extra"),("plus_wave","corrected"))}
        result[branch] = dict(legacy=control,prior={k:saved["counts"][k][-1] for k in control},
                              **{mode:describe(project(branch,table,s,mode)) for mode in MODES})
    unit = accuracy.pop("central")[ix]
    return dict(parameters=dict(name=name,axis=axis,layers=layers),inputs=archive(),
                accuracy=accuracy,central=unit,results=result)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
