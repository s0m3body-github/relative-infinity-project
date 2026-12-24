"""One local potential along the two measured rubidium clouds, with finite tungsten."""
from math import pi,radians,sin
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from foundations.five_dimensional_model.clock_and_fall.ring import phase,records
from .. import links
from . import field,boundary

A = radians(85)
MEAN = 2*(phase.OUTER**3-phase.INNER**3)/(3*(phase.OUTER**2-phase.INNER**2))
CENTRE = MEAN*sin(A)/A
SHAPES = ("full","radial","vertical","arc","lump")


def identity(kind):
    q = field.kernel(24,kind,True)
    f = field.kernel(24,kind)
    if kind=="axis":
        taps = {tuple(sign*int(a==i) for a in range(3)):1. for i in range(3) for sign in (-1,1)}
        taps[0,0,0] = -6.
    else:
        taps = links.stencil(field.ALPHA if kind=="common" else links.PREVIOUS)
    x = np.indices((9,)*3).reshape(3,-1).T-4
    def u(d):
        return q[tuple(abs(x+d).T)]
    lhs = sum(-float(v)*u(d) for d,v in taps.items())
    grad = sum(-float(v)*d[0]*u(d)/2 for d,v in taps.items())
    return dict(equation=float(max(abs(lhs-4*pi*np.all(x==0,axis=1)))),
                derivative=float(max(abs(grad-f[tuple(abs(x).T)]*np.sign(x[:,0])))))


def kernel(n,kind):
    return boundary.isolated(n,kind,8,8,limit=148,scalar=True)


def sector(shape,n):
    if shape=="lump":
        return np.array([[CENTRE,0.,0.]]),np.ones(1)
    if shape not in SHAPES:
        raise ValueError(shape)
    u,w = leggauss(n)
    t,v = leggauss(6*n)
    r = phase.INNER+(u+1)*(phase.OUTER-phase.INNER)/2
    z = u*phase.HEIGHT/2
    rw,zw = r*w,w
    if shape in ("arc","radial"):
        r,rw = np.array([MEAN]),np.ones(1)
    if shape in ("arc","vertical"):
        z,zw = np.zeros(1),np.ones(1)
    r,t,z = np.meshgrid(r,A*t,z,indexing="ij")
    x = np.column_stack(((r*np.cos(t)).ravel(),(r*np.sin(t)).ravel(),z.ravel()))
    weight = np.einsum("i,j,k->ijk",rw,v,zw).ravel()
    return x,weight/weight.sum()


def pencil(f,h,shape,n,frame,end):
    pts,m = sector(shape,n)
    shift = np.array([.37,.19,.41]) if frame=="shift" else np.zeros(3)
    direction = np.array([.6,.8,0.]) if frame=="turn" else np.array([1.,0.,0.])
    pts = pts@np.array([direction,[-direction[1],direction[0],0.],[0.,0.,1.]])
    low = np.array([-5,-5,-end-5])
    high = -low
    maps = []
    step = h
    while True:
        load,start = field.spread(pts/step+shift,m,5)
        v = field.block(f,low-start-load.shape+1,high-start,None)
        maps.append((step,fftconvolve(v,load,mode="valid")/step))
        if end*step>=7.:
            break
        step *= 2
    def potential(z,dx=0.):
        if float(np.max(abs(z)))>=7.:
            raise ValueError("outside arm tube")
        out = np.zeros_like(z)
        remaining = np.ones_like(z)
        for step,grid in maps:
            blend = np.clip(4*(1-abs(z)/(step*end)),0.,1.)
            part = remaining*blend*blend*(3-2*blend)
            use = part>0
            remaining -= part
            if np.any(use):
                x = shift+direction*dx/step-low
                p = np.repeat(x[:,None],np.count_nonzero(use),axis=1)
                p[2] += z[use]/step
                out[use] += part[use]*map_coordinates(grid,p,order=5,prefilter=False)
        return out
    return potential


def paths(panels,drift):
    height = sorted({q.height for q in phase.readings()})
    w,s,z,d = np.asarray(list(phase.time_samples(0.,panels,relative_speed=drift))).T
    middle = z+np.asarray(height)[:,None]
    pairs = []
    for mid,half in ((middle,s),(middle+s,s/13),(middle-s,s/13)):
        pairs.append(np.array([mid+half,mid-half,mid+half-d,mid-half-d]))
    return height,w,np.asarray(pairs)


def predict(u,panels,drift=phase.BRAGG_DRIFT,eps=1.e-5):
    heights,w,z = paths(panels,drift)
    # Repeated arm heights are sampled once for this history.
    knots,index = np.unique(z.ravel(),return_inverse=True)
    def phases(dx=0.,dz=0.):
        values = u(knots+dz,dx)[index].reshape(z.shape)
        differences = (values[:,0]-values[:,1])-(values[:,2]-values[:,3])
        q = (-phase.RECOIL_MASS*phase.G*phase.MASS/phase.HBAR)*(differences@w)
        q[1:] *= 13
        return np.vstack([q,q[0]-(q[1]+q[2])/2])
    nominal = phases()
    dx = (phases(eps)-phases(-eps))/(2*eps)
    dz = (phases(0,eps)-phases(0,-eps))/(2*eps)
    return [dict(height=h,channel=c,value=float(nominal[i,j]),
                 gradient=[float(dx[i,j]),float(dz[i,j])])
            for j,h in enumerate(heights) for i,c in enumerate(records.NAMES)]
