"""Carry only a cell integral and optionally a first moment through local faces."""
import math
import numpy as np
from . import pair as p, transport as t


def limit(mass,moment):
    return np.clip(moment,-mass/6,mass/6)


def launch(z,direction,k,n,phase,order):
    initial = .5*z*np.array(p.DIRECTIONS[direction])
    centres = np.concatenate((-initial,initial))[:,None]
    offset = np.array(t.PHASES[phase]*2)[:,None]
    y = (np.arange(-4*n,4*n)+.5+offset)/n
    lo = np.maximum(y-centres-.5/n,-1.)
    hi = np.minimum(y-centres+.5/n,1.)
    x,w = t.nodes(k)
    half = np.maximum(0.,hi-lo)[:,:,None]/2
    pos = lo[:,:,None]+half*(1+x)
    pieces = p.norm(k)*np.maximum(0.,1.-pos*pos)**k*w*half
    m = pieces.sum(axis=-1)
    first = (n*(pos-(y-centres)[:,:,None])*pieces).sum(axis=-1)
    return y,centres,m,limit(m,first) if order else np.zeros_like(m)


def scatter(m,p,stretch,shift):
    """Deposit a donor's linear polynomial in its own cell and two neighbours."""
    left = np.clip((-.5-shift)/stretch,-.5,.5)
    right = np.clip((.5-shift)/stretch,-.5,.5)
    def integrate(lo,hi,q):
        width,mid = hi-lo,(lo+hi)*.5
        dm = width*(m+12*p*mid)
        dp = (stretch*mid+shift-q)*dm+stretch*p*width**3
        return dm,dp
    mass,first = integrate(left,right,0)
    lm,lp = integrate(-.5,left,-1)
    rm,rp = integrate(right,.5,1)
    mass[:,:-1] += lm[:,1:]
    mass[:,1:] += rm[:,:-1]
    first[:,:-1] += lp[:,1:]
    first[:,1:] += rp[:,:-1]
    # Keep any escaping numerical tail in the edge cell, with zero first moment.
    mass[:,0] += lm[:,0]
    mass[:,-1] += rm[:,-1]
    return mass,first,float(lm[:,0].sum()+rm[:,-1].sum())


def loss(m,p1,k,n,a,mesh):
    factor = .25*(n/(p.norm(k)*a**mesh))**3
    overlaps = (m[:3]*m[3:]+12*p1[:3]*p1[3:]).sum(axis=1)
    linear = factor*np.prod(overlaps)/2
    peak = factor*np.max(np.prod((m+6*abs(p1)).max(axis=1).reshape(2,3),axis=1))
    return [float(linear),float(linear*a**3)],float(peak*max(1.,a**3))


def experiment(motion,z,direction,k,a,mesh,n,phase,order,refine):
    d,b = map(int,motion)
    y,centres,m,first = launch(z,direction,k,n,phase,order)
    original,original_p = m.copy(),first.copy()
    initial,peak = loss(m,first,k,n,1.,mesh)
    vmax = (abs(b-mesh)*4.25 + abs(d-b)*np.max(abs(centres))*max(1.,a**(d-mesh)))
    steps = refine*math.ceil(abs(math.log(a))*n*vmax/.60)
    mass_error = float(np.max(abs(m.sum(axis=1)-1)))
    travel,edge,limiting = 0.,0.,0.
    end = []
    for depart,arrive in ((1.,a),(a,1.)):
        if steps:
            dt = math.log(arrive/depart)/steps
            stretch = math.exp(dt*(b-mesh))
            base = math.expm1(dt*(b-mesh))*n*y
            offset = n*centres*(math.exp(dt*(d-mesh))-stretch)
        for i in range(steps):
            scale = depart*math.exp(dt*i)
            shift = base+offset*scale**(d-mesh)
            travel = max(travel,float(np.max(abs(shift)))+.5*abs(stretch-1))
            if travel>.75:
                raise ArithmeticError("nonlocal transfer")
            m,first,tail = scatter(m,first,stretch,shift)
            edge += tail
            if order:
                limited = limit(m,first)
                limiting += float(np.sum(abs(first-limited)))
                first = limited
            else:
                first.fill(0.)
            mass_error = max(mass_error,float(np.max(abs(m.sum(axis=1)-1))))
            if np.min(m)<-1.e-14:
                raise ArithmeticError("negative demand")
            current = scale*math.exp(dt)
            maxcell = np.prod((m+6*abs(first)).max(axis=1).reshape(2,3),axis=1).max()
            peak = max(peak,float(.25*(n/(p.norm(k)*current**mesh))**3*maxcell*max(1.,current**3)))
        readings,endpoint_peak = loss(m,first,k,n,arrive,mesh)
        peak = max(peak,endpoint_peak)
        end.append(readings)
    return dict(start=initial,end=end[0],back=end[1],steps=steps,mass=mass_error,travel=travel,
                rim=edge,peak=peak,limiting=limiting,
                return_mass=float(np.max(abs(m-original).sum(axis=1))),
                return_moment=float(np.max(abs(first-original_p).sum(axis=1))))
