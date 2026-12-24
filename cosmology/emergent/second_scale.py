"""A common dynamical scale, stationary dressed objects and two source controls."""
from . import scheduled, common_probe as q
from rip_queue.data import sha
from types import SimpleNamespace
import numpy as np
from scipy.special import lambertw
from scipy.integrate import solve_bvp, cumulative_trapezoid

TYPES = dict(X=(.4,1),Y=(q.TYPES["XC"][1],1),S=(.85,3))
LOADS = dict(tiny=.0001,weak=.001,medium=.01,strong=.05)


def model(typ,L,load,power=2,one=False):
    a,count = TYPES[typ]
    mu = 1/L if one else .25
    return SimpleNamespace(angle=a,count=count,mu=mu,alpha=.15*mu,nu=1/L,
                           kappa=0. if one else load/L,power=power,L=L,one=one)


def profile(p,tol=2.e-9,incident=0.,seed=None):
    mu,nu,alpha,kappa,P,N = p.mu,p.nu,p.alpha,p.kappa,p.power,p.count
    H = max(96.,8*p.L)
    def rhs(x,y,w):
        A,B,Q,h,r,b,v = y
        m,D = np.exp(h+b),A*A+B*B
        src = N*2*m*(A*A-B*B)
        V = mu**2*np.exp(P*b)
        return np.vstack((-B*(m+w[0]+D),A*(w[0]-m+D),D,r,V*h+alpha*src,
                          v,nu**2*b+kappa*(src+P*.5*V*h*h/alpha)))
    def bound(l,r,w):
        return np.array([l[1],l[2],l[4],l[6],r[1],r[2]-p.angle,r[4]+mu*r[3],
                         r[6]+nu*r[5]-incident*nu*np.exp(nu*H)])
    if seed is None:
        # A Robin read at eight ranges amplifies truncation in the last
        # geometric panels. Bound the spacing in units of the long range.
        x = np.r_[np.arange(0.,48.,.125),np.linspace(48.,H,1+int(np.ceil((H-48)*nu*80)))]
        m = np.exp(-.15*N*np.sin(p.angle))
        z = q.d.p.c.profile(np.minimum(x,300.),p.angle,m,1.)[0]
        h = -.23*N*np.sin(p.angle)*np.exp(-mu*x)
        b = -kappa/nu*N*np.sin(p.angle)*np.exp(-nu*x)
        guess = np.vstack((z.real,z.imag,cumulative_trapezoid(abs(z)**2,x,initial=0.),h,-mu*h,b,-nu*b))
        w = [m*np.cos(p.angle)]
    else:
        x,guess,w = seed.x,seed.y,seed.p
    result = solve_bvp(rhs,bound,x,guess,p=w,tol=tol,max_nodes=42000)
    if not result.success or result.p[0]<=0:
        raise ArithmeticError(result.message)
    return result


def read(p,z):
    x = z.x
    H = x[-1]
    nodes,wts = np.polynomial.legendre.leggauss(6)
    d = np.diff(x)
    W = (wts[:,None]*d).ravel()
    x = (x[:-1]+(nodes[:,None]+1)*.5*d).ravel()
    A,B,Q,h,r,b,v = z.sol(x)
    m,D,w = np.exp(h+b),A*A+B*B,z.p[0]
    f = 2*p.count*m*(A*A-B*B)
    V = p.mu**2*np.exp(p.power*b)*h*h/p.alpha
    g = f+p.power*.5*V
    U,G = W@V,W@(r*r)/p.alpha
    if p.one:
        tail_h = p.mu*z.y[3,-1]**2/p.alpha
        U += tail_h
        G += tail_h
    Ub,Gb = 0.,0.
    if p.kappa:
        tail_b = p.nu*z.y[5,-1]**2/p.kappa
        Ub = p.nu**2*(W@(b*b))/p.kappa+tail_b
        Gb = (W@(v*v))/p.kappa+tail_b
    Am = W@f
    E = p.count*W@(2*w*D+D*D)+.5*(G+U+Gb+Ub)
    M = 2*p.count*W@(w*D+A*A*(w-m+D)+B*B*(m+w+D))+G+Gb
    if p.one:
        charge = W@(np.cosh(p.mu*x)*f)
        tail = -2*p.mu*np.exp(p.mu*H)*z.y[3,-1]/p.alpha
    else:
        charge = W@(np.cosh(p.nu*x)*g)
        tail = -2*p.nu*np.exp(p.nu*H)*z.y[5,-1]/p.kappa if p.kappa else charge
    return {k:float(v) for k,v in dict(E=E,M=M,Q=2*W@D,w=w,centre=h[0]+b[0],
            U=U,G=G,Ub=Ub,Gb=Gb,virial=E-Am-U-Ub,matter=Am,
            scale=(W@g)/E,charge=charge,tail=tail,R=charge/M).items()}


def trial(key):
    typ,range_,kind,mode,resolution = key.split("_")
    L,tau,P = int(range_),LOADS[kind],2 if mode=="full" else 0
    tol = 1.e-8 if resolution=="base" else 4.e-10
    p = model(typ,L,tau,P)
    core = model(typ,L,0.,P)
    E = read(core,profile(core,tol))["E"]
    z = profile(p,tol)
    data = read(p,z)
    def diff(h):
        def rate(e):
            return float(np.log(profile(p,tol,e,z).p[0]))
        return (rate(h)-rate(-h))/(2*h)
    a,c = diff(.00002),diff(.00001)
    w = float(lambertw(.5*tau*E).real)
    return dict(**data,C=(4*c-a)/3,step=abs(c-a)/3,bare=E,
                prediction=[1/(1+w),1/(1+w/2)] if P else None)


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,n = key.rsplit("_",1)
        panels.setdefault(tag,{})[n] = v
        if max(abs(v["virial"]),abs(v["M"]-v["E"]))>1.e-6 or abs(v["tail"]-v["charge"])>1.e-5:
            flags.append(key+" energy or tail")
    series,eta = {},{}
    for k,j in panels.items():
        if len(j)!=2:
            flags.append(k+" mesh")
            continue
        v = j["fine"]
        series[k] = dict(**v,mesh={f:abs(j["base"][f]-v[f]) for f in ("R","C","E","tail")})
    for k,v in series.items():
        if k.startswith("X_") and "Y"+k[1:] in series:
            y = series["Y"+k[1:]]
            eta[k[2:]] = 2*(v["R"]-y["R"])/(v["R"]+y["R"])
    return dict(series=series,eta=eta)


if __name__=="__main__":
    scheduled.study("second-scale","second_scale",{k:sha(scheduled.AREA/k) for k in (
        "collective_forecast.md","common_probe.py","log_dressing.py","carrier.py")},trial,reduce)
