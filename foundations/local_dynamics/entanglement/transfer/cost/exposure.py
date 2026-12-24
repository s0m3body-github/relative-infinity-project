"""Cross-condition predictions from one unconstrained idle fit per physical preparation."""
import numpy as np
from .. import memory,records

SPLITS = ("short","long","interleaved")
LAWS = ("unchanged","clock","fast","attempt","duration","shuffle","isotropic")
PULSES = ("wP","woP")
GROUPS = ("XY","Z")


def train(n,split):
    return {"short": n<1000,"long": n>=1250,
            "interleaved": (np.arange(len(n))%2==0)&(n!=1000)}[split]


def loss(law,n,scale,power,f,z=False):
    """Negative log retention. One unit of operation loss is per 1000 slots."""
    u = n/scale
    base = u**power
    if law=="unchanged" or (z and law in ("attempt","duration","shuffle")):
        return base+0*f
    if law=="clock":
        return (u/(1+f))**power
    if law=="fast":
        return (u*(1+f))**power
    if law in ("attempt","isotropic"):
        return base+f*(n/1000.)
    if law=="duration":
        return base+f*((4.936*n)/4936.)
    if law=="shuffle":
        return (1-f)*base+f*u
    raise KeyError(law)


def strength(law,n,par,y,u,divisions):
    if law=="unchanged":
        return np.zeros(len(par))
    a,scale,power = par.T[:,:,None,None]
    grid = np.linspace(0.,1.,divisions+1)
    estimate = a*np.exp(-loss(law,n,scale,power,grid[:,None]))
    err = np.sum(((estimate-y[:,None,:])/u)**2,axis=-1)
    return grid[np.argmin(err,axis=-1)]


def perturb(y,u,rng,drift,draws):
    common = rng.normal(size=(draws,1))
    independent = rng.normal(size=(draws,len(y)))
    eps = np.sqrt(drift)*common+np.sqrt(1-drift)*independent
    return np.vstack([y,y+eps*u])


def fit_idle(rng,shared,drift,steps,draws):
    out = {}
    for pulse in PULSES:
        for axis in GROUPS:
            n,y,u = memory.pooled("woL",pulse,axis,shared)
            obs = perturb(y,u,rng,drift,draws)
            _,pars = memory.fit(memory.curves(n,"stretch",steps),obs,u)
            out[pulse,axis] = pars
    return n,out


def target(law,n,par,f,z):
    a,N,p = par.T[:,:,None]
    return a*np.exp(-loss(law,n,N,p,f[:,None],z))


def metrics(estimate,obs,err,hold):
    lo,hi = np.quantile(estimate[1:],[.025,.975],axis=0)
    y = estimate[0]
    z = (y-obs)/err
    out = ((lo>obs+2*err)|(hi<obs-2*err)) & hold
    return dict(mean_abs=float(np.mean(abs(z[hold]))),signed=float(np.mean(z[hold])),
                excluded=out.tolist(),lower=lo.tolist(),upper=hi.tolist(),
                readings=[records.residual(a,(b,c)) for a,b,c in zip(y,obs,err)])


def observed(pulse,axis,shared):
    return memory.pooled("wL",pulse,axis,shared)[1:]


def audit(split,pulse,axis,shared,drift,steps,draws=768):
    # Same resampling across laws and grid refinements. No active reading trains idle.
    rng = np.random.default_rng(815027)
    n,idle = fit_idle(rng,shared,drift,steps,draws)
    mask = train(n,split)
    y,u = observed(pulse,axis,shared)
    active = perturb(y,u,rng,drift,draws)
    data = {}
    for q in PULSES:
        for g in GROUPS:
            data[q,g] = observed(q,g,shared)
    reports = {}
    for law in LAWS:
        if law=="duration":
            # Same exposure under this cadence. Do not select different grid cells on ties.
            f = saved
            np.testing.assert_allclose(4.936*n/4936.,n/1000.,rtol=1.e-13)
        else:
            f = strength(law,n[mask],idle[pulse,"XY"],active[:,mask],u[mask],steps-1)
        if law=="attempt":
            saved = f
        group = {}
        for (q,g),pars in idle.items():
            est = target(law,n,pars,f,g=="Z")
            held = ~mask if q==pulse and g=="XY" else np.ones(len(n),bool)
            row = metrics(est,*data[q,g],held)
            row["outside"] = n[row.pop("excluded")].tolist()
            row["held"] = n[held].tolist()
            # Preserve the individual signs. These share the pooled observations.
            _,individual,errors = memory.series("wL",q,g)
            row["by_sign"] = {key:((est[0]-v)/e).tolist() for key,v,e in zip(
                [sign+s for s in g for sign in ("","-")], individual,errors)}
            group[q+"/"+g] = row
        # The state-preparation amplitude is already represented by detector noise.
        # This is conditional on interpreting normalized transverse loss as dephasing.
        _,N,p = idle["wP","XY"].T[:,:,None]
        s = np.mean(np.exp(-loss(law,np.arange(1,1000),N,p,f[:,None])),axis=1)
        reports[law] = dict(f=float(f[0]),bounds=np.quantile(f[1:],[.025,.975]).tolist(),
                            survival=float(s[0]),survival_band=np.quantile(s[1:],[.025,.975]).tolist(),
                            groups=group)
    return dict(counts=n.tolist(),trained=n[mask].tolist(),draws=draws,
                idle={q+"/"+g:a[0].tolist() for (q,g),a in idle.items()},laws=reports)
