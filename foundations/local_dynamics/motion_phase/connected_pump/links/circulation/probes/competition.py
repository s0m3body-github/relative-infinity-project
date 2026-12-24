"""Conditional predictions for Wu Fig. 4d. Neither individual channel is measured jointly."""
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from quantum.energy_exchange.simultaneous_drives import phases

RULES = ("shared","own","cross","mixed")
LOAD = (np.arange(7)/6.)**4
DRAWS = 512
BLOCKS = 12
CORRS = ("0","0.5","0.9")


def response(p,q,load,strength,rule,overlap=1.):
    # Each source emits one equal-duration square pulse in two slots.
    # A change in the common rate multiplies both accumulated phases identically.
    a,b = np.abs(p),np.abs(q)
    denom = np.maximum(a+b,1.e-20)
    cost = {"shared":(1.,1.),"own":(2*a/denom,2*b/denom),
            "cross":(2*b/denom,2*a/denom)}[rule]
    return tuple(x*((1-overlap)+overlap/(1+strength*load*c)) for x,c in zip((p,q),cost))


def inputs():
    singles, joint = phases.load_data()
    dims = [len(singles[k]) for k in ("Q2","Q4")]
    base = singles["Q2"]+singles["Q4"]
    W = np.array([phases.interpolation(singles["Q2"],d.amplitude,2)+[0.]*dims[1] for d in joint])
    V = np.array([[0.]*dims[0]+phases.interpolation(singles["Q4"],d.amplitude,2) for d in joint])
    return (np.array([d.phase for d in base]),np.array([d.error for d in base]),W,V,
            np.array([d.phase for d in joint]),np.array(phases.forecast(singles,joint).covariance))


def fit(p,q,y,cov):
    # Preassigned low-amplitude interpolation criterion. No held-out joint row enters.
    inv = np.linalg.inv(cov[1:4,1:4])
    h = LOAD[1:4]
    delta = (y-p-q)[...,1:4]
    results = []
    for rule in RULES[:3]:
        a,b = p[...,1:4],q[...,1:4]
        def objective(x):
            u,v = response(a,b,h,np.expand_dims(x,-1),rule)
            d = u+v-y[...,1:4]
            return np.einsum("...i,ij,...j->...",d,inv,d)
        lo,hi = np.zeros(p.shape[:-1]),np.ones(p.shape[:-1])
        for _ in range(36):
            l,r = (2*lo+hi)/3,(lo+2*hi)/3
            left = objective(l) < objective(r)
            lo,hi = np.where(left,lo,l),np.where(left,r,hi)
        x = (lo+hi)*.5
        x = np.where(objective(0.)<=objective(x),0.,x)
        results.append(np.where(objective(1.)<objective(x),1.,x))
    results.append(delta@inv@h/(h@inv@h))
    return np.stack(results,axis=-1)


def predictions(p,q,y,cov):
    theta = fit(p,q,y,cov)
    result = {"ordinary":p+q}
    for i,rule in enumerate(RULES):
        strength = theta[...,i,None]
        if rule == "mixed":
            result[rule] = p+q+strength*LOAD
        else:
            a,b = response(p,q,LOAD,strength,rule)
            result[rule] = a+b
    return theta,result


def schedules(p,q,theta):
    # Tag = log of the ratio of each channel's accumulated phase divided by
    # its solo reference. Only the sum is in the published measurements.
    out = {}
    for i,rule in enumerate(RULES[:3]):
        out[rule] = {}
        for name,c in (("fixed",.02),("low_fit",theta[i])):
            rows = {}
            for j,k in ((6,6),(4,6),(6,4)):
                x,y = p[j],q[k]
                values = []
                for f in (0.,.5,1.):
                    a,b = response(x,y,(j*k/36)**2,c,rule,f)
                    values.append(dict(overlap=f, phase=[a,b], total=a+b,
                        shift_mrad=1.e3*(a+b-x-y), log_ratio=np.log((a/x)/(b/y))))
                rows[f"{j}-{k}"] = values
            out[rule][name] = rows
    return out


def draw(corr,part):
    raw,se,W,V,y,cov = inputs()
    _,joint = phases.load_data()
    rng = np.random.default_rng(20261219+int(part))
    rho = float(corr)
    def dev(n):
        return np.sqrt(1-rho)*rng.normal(size=(DRAWS,n))+np.sqrt(rho)*rng.normal(size=(DRAWS,1))
    singles = raw+se*dev(len(raw))
    obs = y+np.array([d.error for d in joint])*dev(len(y))
    theta,forecasts = predictions(singles@W.T,singles@V.T,obs,cov)
    return dict(corr=corr,part=part, fits=theta.tolist(),
                errors={k:(x[:,4:]-obs[:,4:]).tolist() for k,x in forecasts.items()})


def main():
    raw,se,W,V,y,cov = inputs()
    p,q = raw@W.T,raw@V.T
    theta,forecasts = predictions(p,q,y,cov)
    power,_ = phases.power_forecast(*phases.load_data())
    forecasts["ordinary_power_fit"] = np.asarray(power.predictions)
    return dict(measured=y.tolist(), calibrated=[p.tolist(),q.tolist()],
                low_fit=dict(zip(RULES,theta.tolist())), schedules=schedules(p,q,theta),
                predictions={k:dict(joint=v.tolist(),held_mrad=((v-y)[4:]*1000).tolist(),
                          held_rms_mrad=1000*np.sqrt(np.mean((v-y)[4:]**2)))
                             for k,v in forecasts.items()})


def score():
    pkts,hashes = parents("contact-ratio")
    groups = {c:{} for c in CORRS}
    for params,files in pkts:
        row = files["ratio.json"]
        if any(params[k]!=row[k] for k in params):
            raise ValueError("mislabelled block")
        groups[row["corr"]][int(row["part"])] = row
    summary = {}
    for c,blocks in groups.items():
        if set(blocks)!=set(range(BLOCKS)):
            raise ValueError("missing resample")
        arr = np.concatenate([r["fits"] for r in blocks.values()])
        limits = {}
        for rule in next(iter(blocks.values()))["errors"]:
            v = np.concatenate([r["errors"][rule] for r in blocks.values()])
            limits[rule] = (1000*np.percentile(v,[2.5,50,97.5],axis=0)).tolist()
        summary[c] = dict(fits=np.percentile(arr,[2.5,50,97.5],axis=0).tolist(),
                          low_boundary=np.mean(arr[:,:3]==0.,axis=0).tolist(),
                          high_boundary=np.mean(arr[:,:3]==1.,axis=0).tolist(), held_mrad=limits)
    return dict(main(), sensitivity=summary, inputs=hashes)


def checks():
    from . import test_competition
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(
            test_competition)).wasSuccessful():
        raise AssertionError("spin controls")


if __name__ == "__main__":
    mode,*args = sys.argv[1:]
    if mode=="trial":
        evidence("ratio",draw(*args))
    else:
        checks()
        evidence("summary",main() if mode=="pilot" else score())
    verdict("diagnostic")
