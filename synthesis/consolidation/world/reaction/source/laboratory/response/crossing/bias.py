"""Signed source-on minus source-off Zeeman phases on the frozen tungsten paths."""
from itertools import product
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import fresnel, i0, j0
from . import common as c, launch as l, steer

p,g = c.p,c.p.GRAVITY
UNIT = np.pi*575.15e-6  # rad/s per squared milligauss, F=2
HISTORY = ("base","flight","ramp","linked")
MESH = ("low","fine")
RADII = (.04,.053,.058)
FILES = ("bias.py","test_bias.py","bias.md","launch.py","launch_results.json",
         "steer.py","cloud.py")
PARTS = ["tests",*(f"{h}_{i}_{j}_{mesh}" for h,i,j,mesh in
                   product(HISTORY,range(6),range(3),MESH))]


def effect(b,d):
    return UNIT*(2*b*d+d*d)


@lru_cache(None)
def settings(kind):
    t = np.full(6,p.APEX_DELAY)
    if kind=="base":
        return t,0.,.24
    if kind=="linked":
        return t,.0025,l.distance("rounded",.0025,0.)
    if kind=="flight":
        return t,0.,l.distance("flight",0.,0.)
    import json
    times = json.loads((c.HERE/"launch_results.json").read_bytes())["calibration"]["ramp"]["time"]
    return l.delay(times,.001,0.),0.,l.distance("flight",.001,0.)


def arcs(kind,i,j):
    # Represent each ballistic segment by its vertex height and time relative
    # to the vertex. Split at every change in momentum, including narrow kicks.
    t,d,base = settings(kind)
    tv = p.T+t[i]
    edges = np.unique(steer.bp.recoil_paths(52,d)[0])
    _,_,x = steer.coordinates("mid",d,edges)
    z = x-g*(edges-tv)**2/2-26*p.RECOIL*edges
    dt = np.diff(edges)
    speed = np.diff(z,axis=2)/dt+g*dt/2
    start = -speed/g
    end = start+dt
    peak = z[:,:,:-1]+g*start**2/2
    highest = np.max((peak-g*np.maximum(np.maximum(start,-end),0.)**2/2)[0,0])
    peak += c.H[i]-highest
    records = []
    for bottom,arm in product((0,1),repeat=2):
        records.extend(zip(peak[j,arm]-bottom*base,start[j,arm],end[j,arm],
                           np.full(len(dt),(-1.)**(bottom+arm))))
    return np.array(records)


def dwell(arcs,lo,hi):
    peak,u,v,w = arcs.T
    def above(z):
        t = np.sqrt(np.maximum(0.,2*(peak-z)/g))
        return np.maximum(0.,np.minimum(t,v)-np.maximum(-t,u))
    return float((above(lo)-above(hi))@w)


def nodes(arcs,n):
    peak,u,v,w = arcs.T
    q,s = leggauss(n)
    t = (v+u)[:,None]/2+(v-u)[:,None]*q/2
    return (peak[:,None]-g*t*t/2).ravel(),np.outer(w*(v-u)/2,s).ravel()


def fourier(a,k):
    peak,u,v,w = a.T
    out = np.zeros(len(k),complex)
    out[k==0] = (v-u)@w
    for i in range(0,len(k),384):
        dst = np.arange(i,min(len(k),i+384))
        dst = dst[k[dst]>0]
        if len(dst):
            f = np.sqrt(k[dst,None]*g/np.pi)
            s,c0 = fresnel(f*u)
            d,e = fresnel(f*v)
            integ = ((e-c0)-1j*(d-s))/f
            out[dst] = np.sum(integ*np.exp(1j*k[dst,None]*peak)*w,axis=1)
    return out


def cylinder(a,radius,mesh):
    # Any bounded axial component harmonic inside a cylinder. Transfer a
    # signed path measure back to the circular mean of the lateral boundary.
    L = 16.
    N,cut = (65536,56) if mesh=="low" else (131072,72)
    modes = int(np.ceil(cut*L/(2*np.pi*radius)))
    k = (2*np.pi/L)*np.arange(modes+1)
    coef = fourier(a,k)/i0(k*radius)
    sample = np.fft.irfft(coef,n=N)*N
    grid = np.mean(abs(sample))
    # Linear interpolation of a smooth trigonometric polynomial, followed by
    # the triangle inequality for its integral and the trapezoid on |sample|.
    interpolation = (L/N)**2/6*np.sum(abs(coef)*k*k)
    decay = np.pi*radius/L
    tail = 6*8*p.T*np.exp(-decay*(modes+1))/(-np.expm1(-decay))
    # Compare any finite-cylinder data on [-8,8] with the periodic extension.
    peak,u,v,_ = a.T
    depth = min(L/2-max(peak),L/2+min(peak-g*np.maximum(u*u,v*v)/2))
    assert depth>1.
    guard = 4*8*p.T*np.exp(-depth/radius)/j0(1.)
    upper = grid+interpolation+tail+guard+1.e-8
    return dict(grid=float(grid),interpolation=float(interpolation),tail=float(tail),
                guard=float(guard),upper=float(upper),radius=radius,
                allowance=float(UNIT*(2*41*.1*upper+4*p.T*.1**2)))


def field(z,mesh):
    # Hessian of the inverse distance averaged over the actual volume.
    # Only the azimuthal averages of cos, cos^2 and sin^2 enter on axis.
    order = 8 if mesh=="low" else 14
    x,w = leggauss(order)
    r = p.INNER+(x+1)*(p.OUTER-p.INNER)/2
    w = np.outer(w*r,w)
    w /= w.sum()
    alpha = np.deg2rad(85.)
    c1 = np.sin(alpha)/alpha
    c2 = .5+np.sin(2*alpha)/(4*alpha)
    a = np.zeros((len(z),3,3))
    r = r[:,None]
    for i in range(0,len(z),512):
        sl = slice(i,i+512)
        h = z[sl,None,None]-x*(p.HEIGHT/2)
        d2 = h*h+r*r
        w5 = w/d2**2.5
        a[sl,0,0] = np.sum(w5*(3*r*r*c2-d2),axis=(1,2))
        a[sl,1,1] = np.sum(w5*(3*r*r*(1-c2)-d2),axis=(1,2))
        a[sl,2,2] = np.sum(w5*(3*h*h-d2),axis=(1,2))
        a[sl,0,2] = a[sl,2,0] = np.sum(-3*w5*h*r*c1,axis=(1,2))
    return a


@lru_cache(None)
def probes(mesh):
    nr,nt = (10,96) if mesh=="low" else (18,176)
    x,y,w = steer.cloud.source(nr,nt)
    s,q = leggauss(nr)
    weights = np.outer(w,q/2).ravel()
    locations = [(p.INNER-.01,0.),(p.OUTER+.01,0.),(.073,p.HEIGHT/2+.01),
                 (.073,-p.HEIGHT/2-.01)]
    mat = []
    for a,z in locations:
        pos = np.column_stack((np.repeat(a-x,nr),np.repeat(-y,nr),
                               np.tile(z-s*p.HEIGHT/2,len(x))))
        den = np.linalg.norm(pos,axis=1)
        mat.append((pos.T*(3*weights/den**5))@pos-np.eye(3)*np.sum(weights/den**3))
    return np.array(mat)


def trial(key):
    if key=="tests":
        return c.tests("bias")
    name,i,j,mesh = key.split("_")
    i,j = int(i),int(j)
    a = arcs(name,i,j)
    # Use short time panels even for coincident optical kicks.
    subs = []
    for h,u,v,w in a:
        t = np.linspace(u,v,1+max(1,int(np.ceil((v-u)/.015))))
        subs.extend((h,s,e,w) for s,e in zip(t,t[1:]))
    z,w = nodes(np.array(subs),8 if mesh=="low" else 12)
    B = field(z,mesh)
    first = np.einsum("i,ij->j",w,B[:,2])
    second = np.einsum("i,ijk,ijl->kl",w,B,B)
    gravity = -steer.bp.return_phases.MASS_PHASE*(w@steer.bp.return_phases.axis_potential(z))*c.SCALE[j]
    return dict(gravity=float(gravity),window=dwell(a,-.09,.09),first=first.tolist(),
                second=second.tolist(),caps=[cylinder(a,r,mesh) for r in RADII])


def allowed(base,linear,square,keep):
    z0 = c.pulls(base)[keep]
    a = c.combined(linear)[keep]/np.hypot(c.SE,c.POS)[keep]
    b = c.combined(square)[keep]/np.hypot(c.SE,c.POS)[keep]
    edges = [-1.,1.]
    for x,y,z in zip(z0,a,b):
        for limit in (2.,-2.):
            for root in np.roots([z,y,x-limit]):
                if np.isreal(root) and abs(root)<1:
                    edges.append(float(root.real))
    edges = sorted(set(edges))
    return [[u,v] for u,v in zip(edges,edges[1:])
            if np.all(abs(z0+a*((u+v)/2)+b*((u+v)/2)**2)<=2.)]


def compare(rows,name,mesh):
    def array(key):
        return np.array([[rows[f"{name}_{i}_{j}_{mesh}"][key] for j in range(3)] for i in range(6)])
    base = array("gravity")
    y = l.paths(*settings(name),96)[0]
    np.testing.assert_allclose(base,y,atol=2.e-8,rtol=0.)
    t = array("window")*c.SCALE
    caps = [[rows[f"{name}_{i}_{j}_{mesh}"]["caps"] for j in range(3)] for i in range(6)]
    sample = {f"{b}/{d}":c.score(base+t*effect(b,d)) for b,d in product((0,41),(-.1,.1))}
    needs = float((base[5,1]-c.Y[21]-2*np.hypot(c.SE[21],c.POS[21]))/13)
    for h in caps[5][1]:
        a = 2*41*h["upper"]
        h["required_mG"] = float(2*max(0.,needs)/UNIT/(a+np.sqrt(a*a+16*p.T*max(0.,needs)/UNIT)))
    first,second = array("first"),array("second")
    mat = probes(mesh)
    candidates = []
    def check(n):
        norm = float(max(np.linalg.norm(mat@n,axis=1)))
        u = n/norm
        linear = UNIT*2*41*c.SCALE*(first@u)
        square = UNIT*c.SCALE*(u@second@u)
        intervals = allowed(base,linear,square,c.PRIORITY)
        strict = allowed(base,linear,square,np.ones_like(c.PRIORITY))
        return dict(n=n.tolist(),norm=norm,entry=float((abs(linear[5,1])+abs(square[5,1]))/13),
                    intervals=intervals,strict=strict,linear=linear.tolist(),square=square.tolist())
    for i in range(180):
        angle = np.deg2rad(i)
        candidates.append(check(np.array([np.sin(angle),0.,np.cos(angle)])))
    candidates.append(check(np.array([0.,1.,0.])))
    successful = [k for k in candidates if k["intervals"]]
    best = max(candidates,key=lambda k:k["entry"])
    witness = None
    if successful:
        q = min(successful,key=lambda k:min(abs(x) for pair in k["intervals"] for x in pair))
        interval = min(q["intervals"],key=lambda w:min(map(abs,w)))
        x = sum(interval)/2
        witness = dict(shape=q,amplitude=x,score=c.score(
                      base+x*np.array(q["linear"])+x*x*np.array(q["square"])))
    return dict(base=c.score(base),need=needs,window=t.tolist(),box=sample,caps=caps,
            sector=dict(tested=len(candidates),passing=len(successful),
                strict=sum(bool(k["strict"]) for k in candidates),strongest=best,
                axial=candidates[0],transverse=candidates[90],out=candidates[-1],witness=witness),
            probe=mat.tolist())


def reduce(rows):
    test = rows.pop("tests")
    results,flags = {},[]
    for name in HISTORY:
        pair = {mesh:compare(rows,name,mesh) for mesh in MESH}
        a,b = pair.values()
        diff = float(np.max(abs(np.array(a["probe"])-b["probe"]))/np.max(abs(np.array(b["probe"]))))
        if diff>.001 or a["sector"]["passing"]!=b["sector"]["passing"]:
            flags.append(name)
        results[name] = dict(probe_change=diff,**pair)
    return dict(tests=test,results=results,flags=flags)


if __name__=="__main__":
    c.dispatch("world-bias",PARTS,FILES,trial,reduce)
