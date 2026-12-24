"""A finite local phase store. Run on the scheduler with paired calibration perturbations."""
from functools import lru_cache
import numpy as np
from scipy.special import erf
from scipy.optimize import nnls
from ... import memory
from .. import exposure

PULSES = ("wP","woP")
LAWS = ("idle","kick","clock","share","turn","turn-both","drift","drift-both","release")
PRIMARY = "mixed/fine/single/component/short/common"
DRAWS = 192


def basis(mode,size):
    slopes = {"relax":[0.],"rotate":[2.],"mixed":[0.,4.]}[mode]
    tau = np.geomspace(8.,40000.,size+1)
    return np.concatenate([[0j,1.+0j],*[np.exp((-1.+1j*q)/tau) for q in slopes]])


def leg(n,z):
    # B = sum z^j. V = variance of n consecutive outputs at unit variance per output.
    fixed = z==1.
    denom = np.where(fixed,1.,1.-z)
    ratio = np.where(z==0.,1.,z)
    B = np.where(fixed,n,np.where(z==0.,1.,-np.expm1(n*np.log(ratio))/denom))
    V = np.where(fixed,n*n,n+2*(z*(n-B)/denom).real)
    return V,B


def kernel(n,z,timing,law,strength):
    n = np.asarray(n)[None,:,None]
    x = strength[:,None,None]
    z = z[None,None,:]+0*x
    active = z
    if law.startswith("turn"):
        active = z*np.exp(-x/1000.)
    if law.startswith("drift"):
        active = z*np.exp(1j*x/1000.)
    other = active if law.endswith("-both") else z
    first,B = leg(n,active)
    last,C = leg(n,other)
    cross = (B*other*C).real
    if law=="share":
        first = (1-x)*first+x*n
        cross = np.sqrt(1-x)*cross
    if law=="release":
        cross = (1-x)*cross
    echo = first+last-2*cross
    free = first if timing=="single" else first+last+2*cross
    if min(echo.min(),free.min()) < -1.e-5:
        raise ArithmeticError("negative phase variance")
    return np.maximum(echo,0.),np.maximum(free,0.)


@lru_cache(None)
def response_table(mode):
    # Dimensionless true length / component sigma. Resolve the low-signal region densely.
    x = np.concatenate((np.linspace(0.,8.,4001),np.linspace(8.01,400.,39000)))
    mean = np.sqrt(2/np.pi)*np.exp(-x*x/2)+(x+1/np.where(x==0.,1.,x))*erf(x/np.sqrt(2))
    mean[0] = np.sqrt(8/np.pi)
    scale = np.sqrt(np.maximum(0.,x*x+3-mean*mean)) if mode=="length" else np.ones_like(x)
    return x/scale,mean/scale


def display(m,u,mode):
    if mode=="raw":
        return m
    x,y = response_table(mode)
    return np.interp(m/u,x,y)*u


def measurements(drive,shared,axis="XY"):
    data = [memory.pooled(drive,pulse,axis,shared) for pulse in PULSES]
    return data[0][0],np.array([r[1] for r in data]),np.array([r[2] for r in data])


def training(n,split):
    hold = ~np.isin(n,[1000,3500,5000])
    mask = (n<1000 if split!="interleaved" else (np.arange(len(n))%2==0)&hold)
    return np.array([mask,mask]) & np.array([split!="opposite",split=="opposite"])[:,None]


def sample(y,u,rng):
    return np.concatenate([y[None],rng.normal(y,u,(DRAWS,*y.shape))])


def infer(n,z,timing,mode,y,u,single_width):
    V = np.stack(kernel(n,z,timing,"idle",np.array([0.])),axis=1)[0].reshape(u.size,-1)/2.
    H = np.repeat(np.eye(2),n.size,axis=0)
    design = np.column_stack([H,V])
    norm = np.maximum(1.,np.max(design,axis=0))
    D = design/norm
    ridge = np.diag([0.,0.]+[.05]*len(z))
    pars = []
    for obs in y:
        length = obs.ravel()
        if mode!="raw":
            x,yhat = response_table(mode)
            length = single_width.ravel()*np.interp(length/single_width.ravel(),yhat,x)
        # Stabilize the inverse near zero. The same prescription holds for all laws.
        length = np.maximum(length,.6*u.ravel())
        wt = length/u.ravel()
        A = np.vstack([wt[:,None]*D,ridge])
        b = np.concatenate([-np.log(length)*wt,np.zeros(len(norm))])
        theta,_ = nnls(A,b,maxiter=3000)
        pars.append(theta/norm)
    return np.asarray(pars)


def grids(law,steps):
    if law=="idle":
        return np.array([0.])
    if law.startswith(("turn","drift")):
        return np.concatenate([[0.],np.geomspace(.001,100.,steps)])
    return np.linspace(0.,1.,steps+1)


def attenuation(loss,spread):
    if spread=="gaussian":
        return loss
    k = {"broad":1.,"narrow":4.}[spread]
    return k*np.log1p(loss/k)


def model(n,z,timing,law,x,pars,spread="gaussian"):
    K = np.stack(kernel(n,z,timing,law,x),axis=1)
    loss = np.einsum("fptk,dk->dfpt",K/2,pars[:,2:],optimize=True)
    if law=="clock":
        loss /= (1.+x[None,:,None,None])**2
    loss = attenuation(loss,spread)
    if law=="kick":
        loss += x[None,:,None,None]*(n/1000.)
    return np.exp(-loss-pars[:,None,:2,None])


def scores(n,est,obs,u,hold):
    lo,hi = np.quantile(est[1:],[.025,.975],axis=0)
    y = est[0]
    signed = (y-obs)/u
    miss = ((lo>obs+2*u)|(hi<obs-2*u))&hold
    return dict(mean=float(np.mean(abs(signed[hold]))),values=y,widths=signed,lo=lo,hi=hi,
                central=n[(abs(signed)>2)&hold],outside=n[miss],held=n[hold])


def run(mode,resolution,timing,sensor,split,errors,calibrate=infer,spread="gaussian"):
    size,steps = {"coarse":(5,60),"middle":(10,120),"fine":(20,240)}[resolution]
    z = basis(mode,size)
    rng = np.random.default_rng(815073)
    shared = {"common":1.,"partial":.5,"independent":0.}[errors]
    n,y,u = measurements("woL",shared)
    pars = calibrate(n,z,timing,sensor,sample(y,u,rng),u,measurements("woL",1.)[2])
    _,obs,sigma = measurements("wL",shared)
    # Display bias depends on a single length error, not the error of its mean.
    per_state = measurements("wL",1.)[2]
    targets = sample(obs,sigma,rng)
    mask = training(n,split)
    estimates = {}
    idle = model(n,z,timing,"idle",np.array([0.]),pars,spread)[:,0]
    idle_display = display(idle,measurements("woL",1.)[2],sensor)
    idle_residual = (idle_display[0]-y)/u
    for law in LAWS:
        x = grids(law,steps)
        predictions = model(n,z,timing,law,x,pars,spread)
        loss = np.sum(((display(predictions[:,:,mask],per_state[mask],sensor)-
                        targets[:,None,mask])/sigma[mask])**2,axis=-1)
        ix = np.argmin(loss,axis=1)
        latent = predictions[np.arange(len(ix)),ix]
        fitted = display(latent,per_state,sensor)
        group = {}
        for j,pulse in enumerate(PULSES):
            row = scores(n,fitted[:,j],obs[j],sigma[j],~mask[j])
            _,state,err = memory.series("wL",pulse,"XY")
            row["signed_inputs"] = (display(latent[0,j],err,sensor)-state)/err
            group[pulse] = row
        # The physical trajectory entering the circuit excludes preparation and readout.
        p = pars[:1].copy()
        p[:,:2] = 0.
        s = model(np.arange(1,1000),z,timing,law,x[ix[:1]],p,spread)[0,0,0]
        estimates[law] = dict(strength=x[ix[0]],range=np.quantile(x[ix[1:]],[.025,.975]),
                              edge=bool(ix[0] in (0,len(x)-1)),groups=group,
                              survival=s.mean(),trajectory=s if resolution=="fine" and
                              (mode,timing,sensor,split,errors)==("mixed","single","component","short","common") else [])
    # Phase rotations leave longitudinal populations unchanged.
    _,az,uz = measurements("wL",shared,"Z")
    _,iz,iu = measurements("woL",shared,"Z")
    return dict(n=n,training=n[mask.any(axis=0)],amplitudes=np.exp(-pars[0,:2]),
                phase_variances=pars[0,2:],idle_widths=idle_residual,active=obs,widths=sigma,
                population_transfer=(iz-az)/np.hypot(iu,uz),models=estimates)


def reduce(rows,primary=PRIMARY):
    results = {}
    for key,v in rows.items():
        stats = {}
        for law,m in v["models"].items():
            stats[law] = dict(strength=m["strength"],edge=m["edge"],survival=m["survival"],
                              errors=[r["mean"] for r in m["groups"].values()],
                              misses=[len(r["outside"]) for r in m["groups"].values()],
                              centres=[len(r["central"]) for r in m["groups"].values()])
        results[key] = dict(idle_max=float(np.max(np.abs(v["idle_widths"]))),models=stats)
    refinements = {}
    for key,v in rows.items():
        if "/fine/" not in key:
            continue
        for level in ("coarse","middle"):
            other = key.replace("/fine/",f"/{level}/")
            if other not in rows:
                continue
            for law,m in v["models"].items():
                prior = rows[other]["models"][law]
                change = max(float(np.max(abs(np.subtract(m["groups"][p]["values"],
                             prior["groups"][p]["values"])))) for p in PULSES)
                refinements.setdefault(key,{}).setdefault(level,{})[law] = dict(
                    max_change=change,changed=[p for p in PULSES if
                    m["groups"][p]["outside"]!=prior["groups"][p]["outside"]])
    return dict(primary=rows[primary],cases=results,refinements=refinements)
