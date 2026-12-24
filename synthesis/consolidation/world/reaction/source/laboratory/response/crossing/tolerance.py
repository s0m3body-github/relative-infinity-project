"""Profile the launch time against labels and phases separately. No aperture or position fit."""
import json
from itertools import product

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from . import common as c, launch as l, steer

p,g,v = l.p,l.g,l.v
FILES = ("tolerance.py","test_tolerance.py","tolerance.md","launch.py","launch_results.json",
         "steer.py","cloud.py")
OLD = json.loads((c.HERE/"launch_results.json").read_bytes())["calibration"]
X = np.array(OLD["ramp"]["fit"]["index"])
MODES = ("release","ramp")
BRAKE = sorted(set(range(0,2001,40)) | {300,500,750})
KICK = (0,300,500,750)
MESH = {"low":(48,.001,.00025),"fine":(96,.0005,.000125)}
PARTS = ["tests","limits",*(f"{b}_{k}" for b,k in product(BRAKE,KICK))]


def params(kind,x=X):
    model = l.lattice(kind)
    return x*model[0],l.rise(x,0.,model)


def cost(t,kind,h=c.H):
    u,q = params(kind)
    return .5*np.ptp(h-q-t[...,None]*u,axis=-1)


def interval(u,y,error):
    a,b = np.triu_indices(6,1)
    delta = u[...,b]-u[...,a]
    diff = y[...,b]-y[...,a]
    lo = np.max((diff-2*error)/delta,axis=-1)
    hi = np.min((diff+2*error)/delta,axis=-1)
    return np.maximum(lo,1.15),np.minimum(hi,1.55)


def minimax(kind):
    q = minimize_scalar(lambda t:float(cost(np.asarray(t),kind)),bounds=(1.15,1.55),
                        method="bounded",options={"xatol":1.e-12})
    return float(q.x),float(q.fun)


def thresholds(kind):
    n = np.indices((10,)*5).reshape(5,-1).T+1
    x = np.column_stack((np.zeros(len(n),int),n.cumsum(1)))
    x -= x[:,[l.ANCHOR]]
    u,z = params(kind,x)
    time,err = minimax(kind)
    table = {}
    for mm in (.25,.5,.75,1,1.5,2,2.5,3,4,5):
        a,b = interval(u,c.H-z,mm/1000)
        valid = np.flatnonzero(b>=a)
        table[str(mm)] = dict(count=len(valid),first=[
            dict(index=x[i].tolist(),range=[float(a[i]),float(b[i])]) for i in valid[:10]])
    zero = p.T+p.APEX_DELAY+.38082-26*v/g
    examples = {}
    for delay in (0.,.0003,.0005,.001,.002,.0025,.003):
        t = zero+27*delay
        a = .5*np.ptp(c.H-z-t*u,axis=1)
        j = a.argmin()
        examples[str(delay)] = dict(time=float(t),minimum=float(a[j]),index=x[j].tolist())
    return dict(time=time,minimum=err,windows=table,diagram=examples)


def paths(t,kind,brake,kick,mesh):
    panels,step,_ = MESH[mesh]
    r = l.lattice(kind)
    u = X*r[0]*r[1]/g
    clocks = l.delay(t[:,None]+u,brake,0.)
    assert np.min(clocks)>26*v/g
    t0,w,a,_,_ = steer.flight("nominal",kick,"mid",panels)
    grid = np.arange(-7.,.5,step)
    field = CubicSpline(grid,steer.bp.return_phases.axis_potential(grid),extrapolate=False)
    base = l.distance("flight",brake,0.)
    out = np.empty((len(t),6,3))
    # The apex is after the turn. Re-anchoring its height leaves an affine
    # time shift in velocity and one quadratic correction to displacement.
    top = p.T+p.APEX_DELAY-26*v/g
    for i in range(0,len(t),20):
        sl = slice(i,i+20)
        dt = clocks[sl,:,None]-p.APEX_DELAY
        x = a[None]+(g*dt*(t0-top-dt/2))[:,:,None,None,:]
        y = field(x)-field(x-base)
        out[sl] = ((y[:,:,:,0]-y[:,:,:,1])@w)*c.SCALE
    assert np.isfinite(out).all()
    _,_,wide = steer.bp.recoil_paths(52,kick)
    return out,clocks,float(-np.diff(wide(np.array([p.T])),axis=1)[0,0])


def metrics(a):
    s = np.abs(c.pulls(a))
    return dict(primary=s[:,c.PRIORITY].max(1),all=s.max(1),
                other=s[:,c.PRIORITY & (np.arange(24)<20)].max(1))


def evaluate(kind,brake,kick,mesh):
    step = MESH[mesh][-1]
    minim,_ = minimax(kind)
    times = np.r_[minim,OLD[kind]["fit"]["time"],OLD["nominal"]["time"][3],
                  np.linspace(1.28,1.365,1+round(.085/step))]
    phase,clocks,span = paths(times,kind,brake,kick,mesh)
    loss = metrics(phase)
    errors = cost(times,kind)
    def take(j):
        return dict(time=float(times[j]),error=float(errors[j]),delay=float(clocks[j,3]),
                    index=int(j),values=phase[j].tolist(),upper=float(c.pulls(phase[j])[21]),
                    minus=float(c.pulls(phase[j])[9]),
                    **{k:float(q[j]) for k,q in loss.items()})
    rows = {k:take(i) for i,k in enumerate(("labels","least","printed"))}
    for topic in ("primary","all","other"):
        good = np.flatnonzero(loss[topic]<=2.)
        if len(good):
            rows["minimum_"+topic] = take(good[np.argmin(errors[good])])
    for mm in (.5,.75,1.,1.5,2.,3.,5.):
        good = np.flatnonzero(errors<=mm/1000)
        if len(good):
            for topic in ("primary","other"):
                rows[f"{topic}_{mm}"] = take(good[np.argmin(loss[topic][good])])
    return rows,phase,span


def trial(key):
    if key=="tests":
        return c.tests("tolerance")
    if key=="limits":
        return {k:thresholds(k) for k in MODES}
    b,d = (float(x)*1.e-6 for x in key.split("_"))
    values = {}
    for k in MODES:
        low,x,_ = evaluate(k,b,d,"low")
        fine,y,span = evaluate(k,b,d,"fine")
        same = np.vstack((y[:3],y[3::2]))
        values[k] = dict(change=float(np.max(abs(x-same))),base=l.distance("flight",b,0.),
                         span=span,low=low,fine=fine)
    return values


def reduce(rows):
    test,limits = rows.pop("tests"),rows.pop("limits")
    def winners(kind,mesh,subset):
        pool = {}
        for tag,item in rows.items():
            b,d = map(int,tag.split("_"))
            if subset=="finite" and (b==0 or d==0):
                continue
            if subset=="linked" and (b==0 or b!=d):
                continue
            for key,point in item[kind][mesh].items():
                field = "error" if key.startswith("minimum") else (
                    "other" if key.startswith("other") else "primary")
                if key not in pool or point[field]<pool[key][field]:
                    pool[key] = dict(setting=tag,base=item[kind]["base"],span=item[kind]["span"],**point)
        for key,row in pool.items():
            if key in ("labels","minimum_primary","minimum_all","other_1.0","printed"):
                row["score"] = c.score(np.array(row["values"]))
            del row["values"]
        return pool
    changes = {tag:max(q[k]["change"] for k in MODES) for tag,q in rows.items()}
    ranked = {f"{k}/{m}/{s}":winners(k,m,s) for k,m,s in
              product(MODES,MESH,("full","finite","linked"))}
    return dict(tests=test,limits=limits,ranked=ranked,max_change=max(changes.values()),
                flags=[k for k,x in changes.items() if x>2.e-6])


if __name__=="__main__":
    c.dispatch("world-tolerance",PARTS,FILES,trial,reduce)
