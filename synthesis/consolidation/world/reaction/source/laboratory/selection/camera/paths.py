"""Two coherent exits, erroneous transfers, and first-scattered atoms at a finite camera."""
from itertools import product
from math import exp, pi
from pathlib import Path
import json

import numpy as np
from scipy.special import ndtr
from .. import pulse

HERE = Path(__file__).parent
PROFILE = json.loads((HERE/"profiles_results.json").read_bytes())["profiles"]["nominal_35"]
T = 1.04
TE = 2.6
R = 2000*pulse.phase.RECOIL  # mm/s per momentum class
READ = 2*T+6/R
ORDERS = (2,16,30,60,90)
DT = (300,1000,3000)
WIDTHS = (0.5,2.,8.)
RES = {"lo":(16,96,16384),"hi":(32,192,65536)}
LIFE = (55,75,95)
CUTS = list(product((1,2,3),(.10,PROFILE["blur"],.36)))


def schedule(n,d):
    # The last field records which intended arm receives the kick.
    events = [(0.,0,.5,2),(T,0,1.,2),(2*T,0,.5,2)]
    for j in range(1,n//2):
        events.extend(((j*d,j,1.,1),(T-j*d,j,1.,1),(T+j*d,j,1.,0),(2*T-j*d,j,1.,0)))
    return sorted(events)


def origin(n,d):
    j = n//2
    return R*(j*T-j*(j-1)*d)


def track(rng,n,d,v,half,full):
    events = schedule(n,d)
    size = len(v)
    # Choose one scattering event proportional to area. The copy leaves
    # immediately before that pulse. Its parent continues unperturbed.
    area = np.array([s[2] for s in events])
    ends = np.cumsum(area)
    sample = np.searchsorted(ends,rng.random(size)*ends[-1])
    kick = rng.uniform(-R,R,size)
    scattered = np.empty(size)
    z = TE*v-origin(n,d)
    j = np.zeros(size,dtype=np.int16)
    ok = np.ones(size,bool)
    for i,(t,l,weight,arm) in enumerate(events):
        photons = np.flatnonzero(sample==i)
        scattered[photons] = z[photons]+(READ-t)*kick[photons]
        direction = (j==l).astype(np.int16)-(j==l+1).astype(np.int16)
        direction *= rng.random(size)<(half if weight==.5 else full)
        if weight==1.:
            needed = True if arm==2 else (top if arm else ~top)
            ok &= (direction!=0) | np.logical_not(needed)
        j += direction
        z += R*(READ-t)*direction
        if i==0:
            top = j==1
    assert j.min()>=0 and j.max()<=n//2
    assert max(abs(z[ok]-TE*v[ok]-6*j[ok]))<1.e-7
    return dict(ok=ok,z=z,scattered=scattered,kick=kick,
                before=(ends-area)[sample],area=area[sample],port=j)


def scatter(before,area,n,life):
    return np.exp(-before/(2*life))*(-np.expm1(-area/(2*life)))*(2*n-2)/area


def camera(z,w,b):
    def window(x):
        return ndtr((w-x)/b)-ndtr((-w-x)/b)
    return window(z),window(z-6.)


def source(width,res):
    density,steps,_ = RES[res]
    end = int(max(16,8*width))
    v = np.linspace(-end,end,end*density+1)
    def transfer(w,area):
        a,b = pulse.pulse(v*.001,area,w,steps)
        return abs(b)**2/(abs(a)**2+abs(b)**2)
    g = np.exp(-.5*(v/width)**2)*transfer(300,pi)
    g[[0,-1]] *= .5
    return v,g/g.sum(),transfer(30,pi/2),transfer(60,pi)


def coherent(v,g,p,q,n,w,b):
    # The averaged slow-port population is 2P(1-P). Transmission
    # from each centre into the opposite bin flips the modulation sign.
    sl,sh = camera(v*TE,w,b)
    fl,fh = camera(v*TE+6.,w,b)
    m = g*q**(n-1)
    a = 2*p*(1-p)
    left = float(m@(sl*a+fl*(1-a)))
    right = float(m@(sh*a+fh*(1-a)))
    gain = m*(2*a)*(sl-fl)
    other = m*(2*a)*(sh-fh)
    assert abs(gain.sum()+other.sum())<1.e-11
    # Use the even part for the port difference. A single port may
    # additionally see a signed change of phase under velocity shear.
    pair = (gain-other)/2
    amp = float(pair.sum())
    factor = n*pulse.phase.K/2*1.e-9
    def response(t):
        return float(pair@np.cos(v*(factor*t))/amp)
    time = None
    if n>=30:
        lo,hi = 0.,45.
        assert response(hi)<exp(-.5)
        for _ in range(38):
            mid = (lo+hi)/2
            if response(mid)>exp(-.5):
                lo = mid
            else:
                hi = mid
        time = (lo+hi)/2
    return dict(main=[left,right],amp=amp,time=time,
                shear=np.angle(gain@np.exp(1j*v*(factor*-46.5))).item())


def trial(n,spacing,width,res,replica):
    # Seeds do not depend on host allocation or the order of completion.
    seed = [20261223,n,spacing,int(width*10),RES[res][0],replica]
    rng = np.random.default_rng(seed)
    v,g,p,q = source(width,res)
    idx = rng.choice(len(v),RES[res][2],p=g)
    r = track(rng,n,spacing*1.e-6,v[idx],p[idx],q[idx])
    keep = r["ok"]
    mean = float(g@(q**(n-1)))
    bins = []
    emission = {L:scatter(r["before"],r["area"],n,L) for L in LIFE}
    for w,b in CUTS:
        main = coherent(v,g,p,q,n,w,b)
        output = camera(r["z"],w,b)
        light = camera(r["scattered"],w,b)
        detected = [float((k*keep).mean()) for k in output]
        missed = [float((k*~keep).mean()) for k in output]
        dark = {L:[float((wt*k).mean()) for k in light] for L,wt in emission.items()}
        bins.append(main|dict(sampled=detected,missed=missed,light=dark))
    return dict(seed=seed,n=n,dt_us=spacing,width=width,res=res,replica=replica,
                success=mean,observed_rate=float(keep.mean()),bins=bins)
