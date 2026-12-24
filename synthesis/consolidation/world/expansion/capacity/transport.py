"""Conservative demand transport in physical and expanding coordinates."""
from functools import lru_cache
import math
import numpy as np
from . import pair as p

PHASES = ((0.,0.,0.),(.5,.271,.873))
RESOLUTIONS = (8,16,32,64,128)
SCALES = (.8, 1., 1.25)


@lru_cache(None)
def nodes(k):
    return np.polynomial.legendre.leggauss(k+1)


def interval(left, right, k):
    """Signed exact polynomial quadrature inside the support."""
    x, w = nodes(k)
    a, b = np.clip(left,-1.,1.), np.clip(right,-1.,1.)
    mid, half = (b+a)/2, (b-a)/2
    pts = np.expand_dims(mid,-1)+np.expand_dims(half,-1)*x
    return p.norm(k)*half*np.sum((1.-pts**2)**k*w,axis=-1)


def upwind(start, edges, centres, d, b, mesh, n, a):
    """First-order transfer of six 1-D marginals, in ln a, at fixed grid y."""
    fixed = (b-mesh)*edges[:,1:-1]
    shift = (d-b)*centres
    bound = np.max(np.abs(fixed))+np.max(np.abs(shift))*max(1.,a**(d-mesh))
    if a==1 or bound==0:
        return start, 0., 0
    steps = math.ceil(abs(math.log(a))*n*bound/.72)
    dt = math.log(a)/steps
    mass = start.copy()
    # No incoming or outgoing boundary flux. Track the outer cells separately.
    for i in range(steps):
        speed = n*dt*(fixed+shift*math.exp((d-mesh)*dt*(i+.5)))
        flux = speed*np.where(speed>=0,mass[:,:-1],mass[:,1:])
        mass[:,1:] += flux
        mass[:,:-1] -= flux
    return mass, abs(n*dt)*bound, steps


def transport(motion, z, direction, k, a, mesh, n, phase):
    d,b = map(int,motion)
    initial = .5*z*np.array(p.DIRECTIONS[direction])
    centres = np.concatenate((-initial,initial))[:,None]
    offset = np.array(PHASES[phase]*2)[:,None]
    edges = (np.arange(-4*n,4*n+1)+offset)/n
    x0 = edges-centres
    x = a**(mesh-b)*edges - a**(d-b)*centres
    if np.min(x[:,-1])<1. or np.max(x[:,0])>-1.:
        raise ValueError("insufficient box")
    start = interval(x0[:,:-1],x0[:,1:],k)
    mass = interval(x[:,:-1],x[:,1:],k)
    # Integrate each moving face along the exact characteristic in profile units.
    cross = interval(x, x0, k)
    propagated = start-np.diff(cross,axis=1)
    speed = (mesh-b)*a**(mesh-b)*edges-(d-b)*a**(d-b)*centres
    rate = np.diff(speed*p.norm(k)*np.maximum(1-x**2,0.)**k,axis=1)
    advected, courant, steps = upwind(start,edges,centres,d,b,mesh,n,a)
    budget = max(np.max(abs(mass.sum(axis=1)-1)),np.max(abs(advected.sum(axis=1)-1)),
                 np.max(abs(rate.sum(axis=1))),np.max(abs(propagated.sum(axis=1)-1)))
    if np.min(advected)<-1.e-14 or np.min(mass)<-1.e-14:
        raise ArithmeticError("negative demands")
    return (mass,rate,advected,dict(
        budget_error=float(budget), flux_error=float(abs(propagated-mass).sum(axis=1).max()),
        travel=float(abs(cross).sum()/n), courant=float(courant), steps=steps,
        rim=float(advected[:,[0,-1]].sum())))


def occupancy(mass, rate, advected, trace, mode, z, direction, k, a, mesh, n):
    _,width,c,demand,_ = p.geometry(mode,z,direction,k,a,.25)
    h = a**mesh/n
    volume = h**3
    supply = c*volume
    factor = demand/(2*supply)
    peak = 2*factor*max(np.prod(u.max(axis=1).reshape(2,3),axis=1).max()
                        for u in (mass,advected))
    if peak>1.+1.e-12:
        raise ArithmeticError("overloaded cell")
    def dots(u,v):
        return np.sum(u*v,axis=1)
    overlap = dots(mass[:3],mass[3:])
    rate_overlap = dots(rate[:3],mass[3:])+dots(mass[:3],rate[3:])
    loss = factor*np.prod(overlap)
    change = factor*sum(s*np.prod(np.delete(overlap,i)) for i,s in enumerate(rate_overlap))
    slope = (3*(mesh-int(mode[-1]))*loss-change)/(1-loss)
    numerical = factor*np.prod(dots(advected[:3],advected[3:]))
    wrong = loss*supply*RESOLUTIONS[0]**3
    exact = p.state(mode,z,direction,k,a)
    # Projection onto cell means. Cauchy-Schwarz bounds the omitted covariance.
    selfnorm = (p.axis(0,k)[0]/width)**3
    projected = np.prod(dots(mass,mass).reshape(2,3),axis=1)/volume
    variance = selfnorm-projected
    if np.min(variance)<-1.e-11:
        raise ArithmeticError("negative projection variance")
    bound = demand/(2*c)*math.sqrt(np.prod(np.maximum(0.,variance)))
    raw = dict(loss=loss,g=slope,upwind=numerical,bad_cell=wrong,peak=peak,
               error=abs(loss-exact["loss"]),bound=bound,g_error=abs(slope-exact["g"]),
               upwind_error=abs(numerical-exact["loss"]))
    if not all(math.isfinite(v) for v in (*raw.values(),*trace.values())):
        raise ArithmeticError("nonfinite reading")
    return {**trace, **{k:float(v) for k,v in raw.items()}}


def solve(mode, z, direction, k, a, mesh, n, phase):
    packet = transport(mode[:2],z,direction,k,a,mesh,n,phase)
    return occupancy(*packet,mode,z,direction,k,a,mesh,n)
