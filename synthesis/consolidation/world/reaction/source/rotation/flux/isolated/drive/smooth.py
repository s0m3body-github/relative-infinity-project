"""Two nonoverlapping collinear drives, tested with two independent wave returns."""
import json
from math import ceil,pi,tau
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import pulse as p
from . import study

s = p.s
HERE = study.HERE
RECIPE = HERE.parents[8]/"rip_queue/recipes/world-drive-smooth-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("smooth.md","exact.json","smooth.py","test_smooth.py")
SOURCES = {**study.SOURCES,**{k:sha(HERE/k) for k in FILES},"smooth_recipe":sha(RECIPE)}
EXACT = json.loads((HERE/"exact.json").read_bytes())
TOL = 1.e-10
COLUMNS = ["work_1","work_2","axis","body","face","skew","work_difference","fraction"]
GAPS = [float(a-b) for a,b in (s.l.tensors(k)[1] for k in COLUMNS[2:6])]
M,W = s.t.r.MASSES[0],s.t.OMEGA


def profiles(n,step):
    out = {"spike":np.array([0.,1.,0.])}
    for inv in (8,16):
        length = n*s.c.TIMES[step]/inv
        f = np.sin(pi*np.arange(ceil(length)+1)/length)**4
        f[0] = f[-1] = 0.
        out[str(inv)] = f
    return out


def convolve(f,P):
    d = len(f)-1
    w,c = [],[]
    for k in P:
        h = np.convolve(k,f)
        w.append(.5*f[1:d]@(h[2:d+1]-h[:d-1]))
        c.append(f[1:d]@h[d+1:2*d])
    return np.array([w,c])


def line(pair,dt):
    u,v = pair[0]/(M*W**2)
    j = (pair[1,0]-pair[1,1])*dt/(M*W)
    return [float(u),float(v),*(float(j*b) for b in GAPS),float(u-v),float(2*(u-v)/(u+v))]


def modes(m,n,w,shape,pl):
    L = m/n
    lam,d,o = s.t.modes(m,w*L,shape,pl,s.c.ALPHA)
    return lam/L**2,np.array([d,o])*lam**2/L**7


def spectrum(n,step,w,shape,pl,m):
    """Sum pulse power at the actual frequencies by finite geometric series."""
    lam,weight = modes(m,n,w,shape,pl)
    dt = 1/(n*s.c.TIMES[step])
    x = .5*dt*np.sqrt(lam)
    if x.max()>=1:
        raise ArithmeticError("unstable")
    theta = 2*np.arcsin(x)
    out = {}
    for key,f in profiles(n,step).items():
        d = len(f)-1
        if key=="spike":
            power = np.ones_like(theta)
        else:
            def geom(multiple):
                y = (theta/tau+int(key)*dt*multiple+.5)%1-.5
                return d*np.sinc(d*y)/np.sinc(y)*np.exp(1j*pi*(d-1)*y)
            amp = (6*geom(0)-4*(geom(1)+geom(-1))+geom(2)+geom(-2))/16
            power = abs(amp)**2
        scale = d*np.sinc(d*theta/pi)/np.sinc(theta/pi)
        out[key] = dt**2*np.array([.5*(weight@power),weight@(power*scale)])
    return out


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_smooth")
        z = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    site,step = key.split("-")
    n = int(site)
    dt = 1/(n*s.c.TIMES[step])
    profiles0 = profiles(n,step)
    d = len(profiles0["8"])-1
    r = p.radius(n,16)
    stencil = p.links.stencil(s.c.ALPHA)
    history = p.pulse(2*d+1,0,r,np.array(list(stencil)),np.array(list(stencil.values()))*(dt*n)**2)
    short = p.transform(history,r)
    del history
    m = 2*ceil((r+3*(2*d-1)+1)/2)
    errors,rows,native = {},{},{}
    strict = m<=480
    def check(label,x):
        errors[label] = max(errors.get(label,0.),float(x))
    for w in (16,32):
        if n<2*w:
            continue
        for shape in ("sphere","product"):
            for pl in ("pair","four"):
                label = f"{w}-{shape}-{pl}"
                _,weight = modes(2*r,n,w,shape,pl)
                P = (short@weight.T).T*dt**2
                if shape=="sphere" and (2*n)%w==0 and str(2*n//w) in EXACT["rows"]:
                    z = EXACT["rows"][str(2*n//w)][pl][step]
                    actual = (P[0,1:3]-P[1,1:3])/(tau*n**5)
                    check("exact",s.l.peak(actual-z["value"])/z["scale"])
                periodic = spectrum(n,step,w,shape,pl,n)
                padded = spectrum(n,step,w,shape,pl,m) if strict and m!=n else periodic
                rows[label],native[label] = {},{}
                for tag,f in profiles0.items():
                    pair = convolve(f,P)
                    row = line(pair,dt)
                    rows[label][tag] = row
                    def gap(other):
                        return s.l.peak(np.array(row[:-1])-line(other[tag],dt)[:-1])
                    native[label][tag] = gap(periodic)
                    if strict:
                        check("enlarged",gap(padded))
                    if min(row[:2])<=0. or not np.isfinite(row).all():
                        raise ArithmeticError("invalid input work")
    return dict(rows=rows,errors=errors,native=native,strict=strict,sites=m,dt=dt,
                delay={k:len(v)-1 for k,v in profiles0.items()})


def score():
    data,ids = collect("world-drive-smooth-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not EXACT["flags"] else ["parent"]
    rows,details,maximum,orders,changes = {},{},{},{},{}
    worst = [0.,None]
    strict = 0
    for part in GRID["part"][1:]:
        z = data[part,]["row"]
        strict += int(z["strict"])
        details[part] = {k:v for k,v in z.items() if k!="rows"}
        for label,x in z["errors"].items():
            maximum[label] = max(maximum.get(label,0.),x)
            if x>TOL or not np.isfinite(x):
                flags.append([part,label,x])
        for setting,cases in z["rows"].items():
            key = f"{part}-{setting}"
            rows[key] = cases
            for tag in cases:
                x = z["native"][setting][tag]
                if x>worst[0]:
                    worst = [x,key,tag]
    for key,cases in rows.items():
        n,rest = key.split("-",1)
        fine = rows.get(f"{2*int(n)}-{rest}")
        if fine is None:
            continue
        orders[key] = {}
        for tag in cases:
            orders[key][tag] = {}
            for i in (2,6,7):
                a,b = cases[tag][i],fine[tag][i]
                label = f"{rest}-{tag}-{COLUMNS[i]}"
                z = changes.setdefault(label,dict(smaller=0,larger=0,small=0,flip=0))
                if min(abs(a),abs(b))<=TOL:
                    z["small"] += 1
                    continue
                z["smaller" if abs(b)<abs(a) else "larger"] += 1
                z["flip"] += int(a*b<0)
                orders[key][tag][COLUMNS[i]] = float(np.log2(abs(a/b)))
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                strict=strict,native=worst,columns=COLUMNS,rows=rows,details=details,
                orders=orders,changes=changes)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
