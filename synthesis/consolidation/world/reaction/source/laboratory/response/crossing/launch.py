"""Recover timing information in the launch heights without looking at the nine phases."""
from itertools import product

import numpy as np
from . import common as c, steer

p = c.p
v, g = p.RECOIL, p.GRAVITY
KINDS = ("release","ramp","blue","nominal")
BRAKE = (0,300,500,1000,1500,2000,2500,3000,3500,4000)
LATER = (0,300,500,1000,2000,3000)
PARTS = ["tests","labels",*(f"{q}_{t}" for q,t in product(KINDS,BRAKE))]
FILES = ("launch.py","launch.md","test_launch.py","steer.py","cloud.py")
ANCHOR = 3


def lattice(kind):
    # One Bloch oscillation adds two launch photon momenta. Ramp acceleration
    # denotes the optical acceleration before subtracting gravity.
    ratio = 1+90.e9/(299792458/780.24121e-9) if kind=="blue" else 1.
    return 2*v*ratio, (1. if kind=="release" else 1.-1/80)


def rise(index,time,model):
    step,f = model
    u = np.asarray(index)*step
    return (time-(1-f)*54*v/g)*u+f*u**2/(2*g)


def fit(h,model):
    h = np.asarray(h)
    # Independent adjacent changes. Use all 1..10 two-recoil increments.
    n = np.indices((10,)*(len(h)-1)).reshape(len(h)-1,-1).T+1
    x = np.column_stack((np.zeros(len(n),int),n.cumsum(1)))
    x -= x[:,[ANCHOR]]
    y = h-rise(x,0.,model)
    u = x*model[0]
    a = u-u.mean(1)[:,None]
    t = np.sum(a*y,axis=1)/np.sum(a*a,axis=1)
    z = (y-u*t[:,None]).mean(1)
    err = z[:,None]+rise(x,t[:,None],model)-h
    peak = np.max(abs(err),axis=1)
    valid = np.flatnonzero((t>=1.15)&(t<=1.55))
    best,nextone = valid[np.argsort(peak[valid])[:2]]
    return dict(index=x[best].tolist(),time=float(t[best]),height=float(z[best]),
        error=err[best].tolist(),max=float(peak[best]),runner=float(peak[nextone]),
        runner_index=x[nextone].tolist(),searched=len(n),in_range=len(valid))


def labels(kind):
    model = lattice(kind)
    s = fit(c.H,model)
    prefix = fit(c.H[:-1],model)
    trial = np.arange(1,11)+prefix["index"][-1]
    predict = prefix["height"]+rise(trial,prefix["time"],model)
    nearest = np.argmin(abs(predict-c.H[-1]))
    x = np.array(s["index"])
    origin = s["time"]
    # Interpret the printed starting momentum and duration literally at the
    # zero-nearest setting as a separate test, without estimating its time.
    if kind=="nominal":
        origin = (2200*v+54*v)/g-.017
    times = origin+model[0]*model[1]*x/g
    predicted = c.H[ANCHOR]+rise(x,origin,model)
    available = times[ANCHOR]-.38082-p.T-p.APEX_DELAY+26*v/g
    return dict(model=model,fit=s,prefix=prefix,possible=predict.tolist(),
        nearest=int(trial[nearest]),held=float(predict[nearest]-c.H[-1]),
        anchored=(predicted-c.H).tolist(),time=times.tolist(),budget=float(available),
        implied_pair_ms=float(1000*available/27))


def distance(history,brake,wait):
    # Optical acceleration continues for 0.82 ms after the slow cloud is released.
    if history=="fixed":
        return .24
    start = .24 if history=="rounded" else 110*v*(.380+.00082/2)
    return start+27*56*v*brake+2*v*wait


def delay(times,brake,wait):
    return np.asarray(times)-.38082-27*brake-wait+26*v/g-p.T


def paths(delays,kick,base,panels):
    times,momentum,wide = steer.bp.recoil_paths(52,kick)
    edges = np.unique(times)
    # The upper maximum can occur during the mirror train. Evaluate each
    # constant-momentum segment and flag such clocks in the height inversion.
    tv = p.T+np.asarray(delays)[:,None]
    m = momentum[np.searchsorted(times,edges[:-1],side="right"),0]
    peak_t = np.clip(tv+v*(m-26)/g,edges[:-1],edges[1:])
    def free(t):
        return -g*(t-tv)**2/2-26*v*t
    peak = (free(peak_t)+wide(peak_t.ravel())[:,0].reshape(peak_t.shape)).max(1)
    t,w = np.concatenate([p.gauss4(l,r,max(1,int(np.ceil((r-l)*panels/p.T))))
                          for l,r in zip(edges,edges[1:])]).T
    _,_,arms = steer.coordinates("mid",kick,t)
    a = arms[None]+(free(t)+(c.H-peak)[:,None])[:,None,None,:]
    field = steer.bp.return_phases.axis_potential
    u = field(a)-field(a-base)
    phase = (u[:,:,0]-u[:,:,1])@w*(-steer.bp.return_phases.MASS_PHASE)*c.SCALE
    return phase,float(-np.diff(wide(np.array([p.T])),axis=1)[0,0])


def trial(key):
    if key=="tests":
        return c.tests("launch","simulator.test_stanford_timing","simulator.test_bragg_exchange")
    if key=="labels":
        return {k:labels(k) for k in KINDS}
    kind,us = key.split("_")
    start = labels(kind)["time"]
    brake = float(us)*1.e-6
    rows = {}
    for wait in (0.,.01,.03):
        delays = delay(start,brake,wait)
        for kick_us,history in product(LATER,("fixed","rounded","flight")):
            kick = kick_us*1.e-6
            base = distance(history,brake,wait)
            a,span = paths(delays,kick,base,48)
            b,_ = paths(delays,kick,base,96)
            # If the stationary point lies after the last upper-arm deceleration,
            # it is the global maximum since velocity decreases during the turn.
            regular = bool(min(delays)-26*v/g>=0)
            s = c.score(b)
            rows[f"{history}/{int(1000*wait)}/{kick_us}"] = dict(
                base=base,span=span,delay=delays.tolist(),regular=regular,
                diagram_ms=float(1000*(delays[ANCHOR]-p.APEX_DELAY)),
                rounded_span=bool(.245<=span<=.255),rounded_base=bool(.235<=base<=.245),
                change=float(abs(a-b).max()),worst=s["worst"],upper=s["pull"][21],
                keep=not s["lost"],all=not s["miss"],values=b.tolist())
    return rows


def reduce(rows):
    tests,calibration = rows.pop("tests"),rows.pop("labels")
    allrows = {k+"/"+tag:r for k,sub in rows.items() for tag,r in sub.items()}
    def summary(data):
        if not data:
            return dict(total=0)
        def record(key):
            row = data[key]
            return dict(name=key,**row,score=c.score(np.array(row["values"])))
        best = min(data,key=lambda k:data[k]["worst"])
        closest = min(data,key=lambda k:abs(data[k]["diagram_ms"]))
        return dict(total=len(data),keep=sum(v["keep"] for v in data.values()),
                    all=sum(v["all"] for v in data.values()),best=record(best),
                    closest=record(closest),range=[min(v["upper"] for v in data.values()),
                                                  max(v["upper"] for v in data.values())])
    groups = {}
    for kind in KINDS:
        for clock in ("flight","rounded","fixed"):
            sub = {k:v for k,v in allrows.items() if k.startswith(kind+"_") and
                   k.split("/")[1]==clock and v["regular"]}
            eligible = {k:v for k,v in sub.items() if v["rounded_span"]}
            short = {k:v for k,v in eligible.items() if k.split("/")[2]=="0"}
            same = {k:v for k,v in short.items() if k.split("_")[1].split("/")[0]==k.split("/")[-1]}
            groups[kind+"/"+clock] = dict(full=summary(sub),mirror=summary(eligible),
                consecutive=summary(short),linked=summary(same),
                rounded=summary({k:v for k,v in eligible.items() if v["rounded_base"]}))
    flags = [k for k,v in allrows.items() if v["change"]>2.e-6]
    return dict(tests=tests,calibration=calibration,groups=groups,
                total=len(allrows),outside=sum(not v["regular"] for v in allrows.values()),
                max_change=max(v["change"] for v in allrows.values()),flags=flags)


if __name__=="__main__":
    c.dispatch("world-launch",PARTS,FILES,trial,reduce)
