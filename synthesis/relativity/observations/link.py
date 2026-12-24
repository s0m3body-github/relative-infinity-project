"""J1537 joint consistency in the original astrometric and radio error coordinates."""
from functools import lru_cache
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares
from rip_queue.science import evidence,verdict
from . import j1537 as j, schedule as s,galactic as g

KINDS=tuple(k for k in s.KINDS if k!="heavy")
LAWS=("alternate","reference")
HEIGHTS=("plane","raised")
MODES={"clock":("gamma",),"decay":("decay",),"both":("gamma","decay"),
       "full":("gamma","decay","range","spin")}
VARY=[0,1,2,3,5]


def sky(kind,trial=None):
    x,y,v,r=s.inputs()
    mat=s.noise(kind,x,v,r)
    op=s.operator(x,mat)
    nominal=op@y
    # Factor with parallax first so its support is a simple bound.
    cov=(op@mat@op.T)[2:,2:]
    factor=np.linalg.cholesky(cov[::-1,::-1])[::-1]
    obs=nominal[2:] if trial is None else trial
    def score(p):
        d=y-x[:,2:]@p
        z=s.operator(x[:,:2],mat)@d
        e=x[:,:2]@z-d
        return float(e@np.linalg.solve(mat,e)),e.reshape(2,-1).T
    a,err=score(obs)
    b,_=score(nominal[2:])
    return nominal[2:],factor,b,err.tolist(),a-b


@lru_cache(None)
def force(field,height):
    t=j.catalog()
    if height=="plane":return t["fields"][field]["projection"]
    m=g.model(field)
    def pair(d):return g.shift(m,d,*t["direction"],g.P,80,h=.0208)
    np.testing.assert_allclose(pair(.94),t["fields"][field]["at_094_height"],atol=1.e-9)
    return [pair(d).sum() for d in t["kpc"]]


@lru_cache(None)
def inertia():
    return j.epochs.stellar_table("stress","smooth",120)[0]


def setup(noise,field,height,law):
    a,b,_,_,_=sky(noise)
    return dict(a=a,b=b,table=force(field,height),law=law,noise=noise)


def predict(ctx,u):
    mu=ctx["a"]+ctx["b"]@u[:3]
    distance=1/mu[2]
    grid=j.catalog()["kpc"]
    if not grid[0]<=distance<=grid[-1]:raise ValueError("outside field")
    field=np.interp(distance,grid,ctx["table"])
    shk=np.sum(mu[:2]**2)*(np.pi/(180*3600000*g.YR))**2*distance*g.KPC*g.P/g.C*1.e15
    v=j.CENTRE.copy()
    v[VARY]+=j.ERR[VARY]*u[3:]
    q=j.orbit(v[:,None],inertia(),ctx["law"],"shape","nominal")
    offset=(field+shk)*v[0]/j.CENTRE[0]
    decay=float(j.decay(q,offset)[0])
    out={k:float(q[k][0]) for k in ("mass_a","mass_b","gamma","shape","range","spin","quad","potential","motion")}
    return dict(out,sky=mu.tolist(),decay=decay,intrinsic=decay-offset,
                field=float(field*v[0]/j.CENTRE[0]),shk=float(shk*v[0]/j.CENTRE[0]))


def reference(ctx):
    state=predict(ctx,np.zeros(8))
    return {k:state[k] for k in MODES["full"]}


def measure(state,obs):
    return {k:(state[k]-obs[k])/j.OBS[k][1 if state[k]<obs[k] else 2] for k in MODES["full"]}


def solve(ctx,mode,rho,obs):
    indices=MODES[mode]
    # The correlation here is a sensitivity between gamma and the apparent
    # derivative. Radio covariance was not released with the marginal values.
    def residual(u):
        z=measure(predict(ctx,u),obs)
        q=np.array([z[k] for k in indices])
        if rho:q[1]=(q[1]-rho*q[0])/np.sqrt(1-rho*rho)
        return np.r_[u,q]
    lo=np.full(8,-4.)
    hi=np.full(8,4.)
    lo[0]=max(lo[0],(1/2.25-ctx["a"][2])/ctx["b"][2,0]+1.e-7)
    hi[0]=min(hi[0],(4-ctx["a"][2])/ctx["b"][2,0]-1.e-7)
    fit=least_squares(residual,np.zeros(8),bounds=(lo,hi),jac="3-point",max_nfev=70)
    if not fit.success:raise ValueError("profile failed")
    state=predict(ctx,fit.x)
    _,_,_,err,delta=sky(ctx["noise"],np.array(state["sky"]))
    np.testing.assert_allclose(delta,sum(fit.x[:3]**2),atol=1.e-7)
    return dict(cost=float(2*fit.cost),delta_sky=delta,shifts=fit.x.tolist(),state=state,
                active=fit.active_mask.tolist(),optimality=float(fit.optimality),
                error_mas=err,z=measure(state,obs))

def trial(noise,field,height):
    obs={k:j.OBS[k][0] for k in MODES["full"]}
    _,_,base,err,_=sky(noise)
    result={}
    for law in LAWS:
        ctx=setup(noise,field,height,law)
        frozen=predict(ctx,np.zeros(8))
        solved={m:solve(ctx,m,0.,obs) for m in MODES}
        for rho in (-.6,.6):solved[f"both/{rho}"]=solve(ctx,"both",rho,obs)
        # Each nested fit must be at least as expensive as its unconstrained parent.
        cost={k:v["cost"] for k,v in solved.items()}
        if (max(cost["clock"],cost["decay"])>cost["both"]+1.e-6
            or cost["both"]>cost["full"]+1.e-6):raise ValueError("nesting")
        result[law]=dict(frozen=frozen,z=measure(frozen,obs),profiles=solved)
    return dict(noise=noise,field=field,height=height,base=base,error_mas=err,result=result)


def reduce(packets):
    todo={(n,f,h) for n in KINDS for f in g.MODELS for h in HEIGHTS}
    rows={}
    for p,files in packets:
        a=files["link.json"]
        key=tuple(p[k] for k in ("noise","field","height"))
        if key not in todo or key!=(a["noise"],a["field"],a["height"]):raise ValueError("bad fit")
        todo.remove(key)
        rows["/".join(key)]=a
    if todo:raise ValueError("incomplete")
    summary={}
    for n in KINDS:
        group=[v for v in rows.values() if v["noise"]==n]
        for law in LAWS:
            tables=[v["result"][law]["profiles"] for v in group]
            stats={}
            for name in tables[0]:
                scores=[v[name]["cost"] for v in tables]
                stats[name]=dict(cost=[min(scores),max(scores)],bounds=sum(any(v[name]["active"]) for v in tables),
                                 max_gradient=max(v[name]["optimality"] for v in tables))
            summary[n+"/"+law]=stats
    return dict(summary=summary,rows=rows)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1537-link")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_link
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_link)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("profile checks")
        evidence("link",trial(*sys.argv[1:]))
    verdict("diagnostic")
