"""Local time-reversible radial displacement, signed flux and clocks linked by a test ray."""
from itertools import product
from math import ceil, sqrt
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import shell as s

DIRECTIONS = ("out","in")
SHAPES = ("single","opposed")
LEVELS = ("200","400","800")
DT = ("0.65","0.325")
SAMPLES = np.linspace(0,2,193)


def apply(op,x):
    diag,other = op
    r = diag*x
    r[1:] += other*x[:-1]
    r[:-1] += other*x[1:]
    return r


def reverse(op,dt,end,velocity,steps):
    y = end
    old = y-dt*velocity-.5*dt**2*apply(op,y)
    for _ in range(steps):
        old,y = y,2*y-old-dt**2*apply(op,y)
    v = (y-old)/dt-.5*dt*apply(op,y)
    return y,v


def transport(endpoint_a,endpoint_b,path_rate,delay):
    # Positive sign means a longer reception interval per emitted proper tick.
    return endpoint_b-endpoint_a+path_rate@delay


def gauge(direction):
    # A common infinitesimal lapse multiplier 1+a*t+b*t^2 changes the
    # null delay by its negative line integral. Midpoint quadrature is exact.
    times = SAMPLES
    delay = np.linspace(.001,.003,64)
    if direction=="in":
        delay = delay[::-1]
    freq = lambda t:.3*t-.17*t*t
    ray = times[:,None]+np.cumsum(delay)-.5*delay
    return float(max(abs(transport(freq(times),freq(times+sum(delay)),-.3+.34*ray,delay))))


def observer(grid,direction,vel,dt,scale):
    # Interpolate velocity at the midpoint of each null step. Integrate the
    # local lapse variation only at the two endpoint shells.
    n = grid["n"]
    start,stop = n//2,(4*n//5 if direction=="out" else n//5)
    cells = np.arange(min(start,stop),max(start,stop))
    if direction=="in":
        cells = cells[::-1]
    f,q,g,sound = [grid[k] for k in ("f","q","g","s")]
    delay = (grid["dr"]/(f*np.sqrt(q)))[cells]
    emit = SAMPLES*scale
    ray = emit[:,None]+(np.cumsum(delay)-.5*delay)
    def sample(table,t,i):
        j = np.floor(t/dt).astype(int)
        frac = t/dt-j
        return (1-frac)*table[j,i]+frac*table[j+1,i]
    # columns correspond to noncentral nodes 1 through n.
    right,left = sample(vel,ray,cells),sample(vel,ray,cells-1)
    rate = (right-left)/grid["dr"][cells]
    avg = .5*(right+left)
    local = sound[cells]*(rate+(2/grid["mid"][cells]-g[cells])*avg)
    path_rate = rate-g[cells]*avg-local
    def endpoint(i,time):
        k = np.array([i-1,i])
        slope = (vel[:,k]-vel[:,k-1])/grid["dr"][k]
        avg = .5*(vel[:,k]+vel[:,k-1])
        rate = np.mean(sound[k]*(slope+(2/grid["mid"][k]-g[k])*avg),axis=1)
        lapse = np.r_[0.,np.cumsum((rate[:-1]+rate[1:])*(dt/2))]
        return np.interp(time,np.arange(len(lapse))*dt,lapse)
    a = endpoint(start,emit)
    b = endpoint(stop,emit+delay.sum())
    observed = transport(a,b,path_rate,delay)
    return dict(observed=observed.tolist(),endpoints=(b-a).tolist(),path=(observed-b+a).tolist(),
                simultaneous=(endpoint(stop,emit)-a).tolist(),delay=float(delay.sum()),
                observed_peak=float(max(abs(observed))))


def measure(gas,index,law,direction,shape,n,courant):
    star = s.anchors(gas,"0")[index]
    grid = s.operators(s.background(gas,star),n,"uniform")
    m = np.sqrt(grid["mass"][law])
    op = s.normalized(grid["force"],grid["mass"][law])
    q,f,dr,cs = [grid[k] for k in ("q","f","dr","s")]
    radius = grid["u"][1:]
    sound = np.sqrt(cs/s.response(q,law))
    light = f*np.sqrt(q)
    crossing = sum((dr/(light*np.sqrt(cs)))[n//5:4*n//5])
    bound = max(abs(op[0])+np.r_[0.,abs(op[1])]+np.r_[abs(op[1]),0.])
    end = 2*crossing+sum((dr/light)[n//5:4*n//5])
    steps = ceil(end*sqrt(bound)/(2*courant))+3
    if steps*n>54000000:
        raise ArithmeticError("memory budget")
    dt = end/(steps-2)
    center = .25 if direction=="out" else .75
    z = (radius-center)/.1
    v = np.maximum(1-z*z,0.)**5
    if shape=="opposed":
        v *= 5*z
    # Linear response per unit peak velocity in units of R/crossing.
    v /= max(abs(v))*crossing
    initial = m*v
    energy = .5*(initial@initial)
    cut = n//2
    sign = 1 if direction=="out" else -1
    use = slice(cut,None) if direction=="out" else slice(None,cut)
    front = slice(35*n//100,cut) if direction=="out" else slice(cut,65*n//100)
    earliest = sum((dr/light)[front])
    acoustic = sum((dr/(light*sound))[front])
    old = -dt*initial
    y = np.zeros_like(initial)
    drift = early = maxflow = impulse = flux = error = cuterror = 0.
    vel = np.empty((steps+1,n))
    for j in range(steps+1):
        force = -apply(op,y)
        nxt = 2*y-old+dt**2*force
        center_v = (nxt-old)/(2*dt)
        vel[j] = center_v/m
        # The half-step invariant on a subdomain uses the symmetrized
        # cross-time bond at the cut. For a diagonal site partition
        # <y_j,K y_{j+1}> alone also requires an asymmetric current.
        half = (nxt-y)/dt
        local = .5*(half**2-.5*(force*nxt-y*apply(op,nxt)))
        flux += .5*sign*dt*op[1][cut-1]*(center_v[cut-1]*y[cut]-y[cut-1]*center_v[cut])
        drift = max(drift,abs(np.sum(local)/energy-1))
        cuterror = max(cuterror,abs(np.sum(local[use])-flux)/energy)
        maxflow = max(maxflow,flux/energy)
        if j*dt < earliest*.95:
            early = max(early,abs(half[use]@half[use])/(2*energy))
        impulse += dt*(m@force)
        error = max(error,abs(m@(half-initial)-impulse)/sqrt(2*energy*(m@m)))
        if j<steps:
            old,y = y,nxt
    rev = []
    for velocity in (-center_v,np.where(abs(z)<1,-center_v,center_v)):
        x,w = reverse(op,dt,y,velocity,steps)
        rev.append(sqrt(((w+initial)@(w+initial)+x@x/crossing**2)/(2*energy)))
    read = observer(grid,direction,vel,dt,crossing)
    return dict(index=index,steps=steps,dt=float(dt),unit_seconds=grid["seconds"],
        scale=float(crossing),energy_drift=float(drift),cut_residual=float(cuterror),
        momentum_residual=float(error),transfer=float(maxflow),net=float(flux/energy),
        early=float(early),light=float(earliest),acoustic=float(acoustic),
        max_speed=float(max(sound)),reverse=rev[0],partial=rev[1],**read)


def diff(a,b,name="observed"):
    x,y = np.array(a[name]),np.array(b[name])
    return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-14))


def run(gas,law,direction,shape,level,courant):
    parameters = dict(gas=gas,law=law,direction=direction,shape=shape,level=level,courant=courant)
    rows = [measure(gas,star["index"],law,direction,shape,int(level),float(courant))
            for star in s.anchors(gas,"0")]
    return dict(parameters=parameters,inputs=s.hashes(),rows=rows)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
