"""Static Green function of the selected real links. Distances in mesh pitches."""
from math import pi
import numpy as np
from scipy import fft
from scipy.interpolate import BSpline
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from .. import directions,links

SOLUTION, = [v for v in directions.roots() if v["admissible"]]
ALPHA = SOLUTION["alpha"]


def kernel(n,kind="common",scalar=False):
    """Antiperiodic in each coordinate over 2n. Store the x component on one octant."""
    if kind not in ("axis","prior","common"):
        raise ValueError(kind)
    alpha = ALPHA if kind=="common" else links.PREVIOUS
    k = (np.arange(n)+.5)*(pi/n)
    p = 4*np.sin(k/2)**2
    y,z = p[None,:,None],p[None,None,:]
    u = np.empty((n,n,n))
    for j in range(0,n,8):
        x = p[j:j+8,None,None]
        total = x+y+z
        if kind=="axis":
            ratio = 1/total
        else:
            a,b,c = (links.factor(t,total,alpha) for t in (x,y,z))
            eigen = x*a*a+y*b*b+z*c*c
            jac = a*a-2*alpha*x*a-2*(alpha+1/24)*(y*b+z*c)
            ratio = (1 if scalar else jac)/eigen
        u[j:j+8] = ratio if scalar else np.sin(k[j:j+8,None,None])*ratio
    for i in (2,1):
        u = fft.dct(u,type=2,axis=i,overwrite_x=True,workers=1)
    if scalar:
        u = fft.dct(u,type=2,axis=0,overwrite_x=True,workers=1)
        u *= 4*pi/(2*n)**3
        return u
    u = fft.dst(u,type=2,axis=0,overwrite_x=True,workers=1)
    # The sine transform starts at separation one.
    for j in range(n-1,0,-1):
        u[j] = u[j-1]
    u[0] = 0.
    u *= 4*pi/(2*n)**3
    return u


def block(u,lo,hi,i):
    v = [np.arange(a,b+1) for a,b in zip(lo,hi)]
    if max(int(abs(x).max()) for x in v)>=len(u):
        raise ValueError("outside central octant")
    if i is None:
        return u[np.ix_(*(abs(x) for x in v))]
    q = u.swapaxes(0,i)[np.ix_(*(abs(x) for x in v))]
    shape = [1,1,1]
    shape[i] = -1
    return q*np.sign(v[i]).reshape(shape)


def verify(kind):
    f = kernel(24,kind)
    if kind=="axis":
        taps = {tuple(sign*int(a==i) for a in range(3)):1. for i in range(3) for sign in (-1,1)}
        taps[0,0,0] = -6.
    else:
        taps = links.stencil(ALPHA if kind=="common" else links.PREVIOUS)
    r = range(-4,5)
    x = np.indices((len(r),)*3).reshape(3,-1).T-4
    def read(y):
        return f[tuple(abs(y).T)]*np.sign(y[:,0])
    lhs = sum(-float(v)*read(x+d) for d,v in taps.items())
    # F = -grad G. The first moment acting on an impulse has the opposite sign.
    rhs = np.array([2*pi*t[0]*float(taps.get(tuple(t),0)) for t in x])
    return dict(equation=float(max(abs(lhs-rhs))),opposite=float(max(abs(read(x)+read(-x)))),
                missing=float(max(abs(rhs))))


def spread(x,w,order):
    """Integrate a positive cardinal spline for each surveyed mass element."""
    if order not in (1,3,5):
        raise ValueError("odd cardinal degree required")
    t = (order+1)//2
    bins = np.floor(x).astype(int)[:,:,None]+np.arange(1-t,t+1)
    law = BSpline.basis_element(np.arange(-t,t+1),extrapolate=False)
    weights = law(bins-x[:,:,None])
    start = bins.min(axis=(0,2))
    shape = bins.max(axis=(0,2))-start+1
    i,j,k = (bins-start[None,:,None]).transpose(1,0,2)
    flat = (i[:,:,None,None]*shape[1]+j[:,None,:,None])*shape[2]+k[:,None,None,:]
    data = np.einsum("i,ij,ik,il->ijkl",w,weights[:,0],weights[:,1],weights[:,2])
    return np.bincount(flat.ravel(),weights=data.ravel(),minlength=int(np.prod(shape))).reshape(shape),start


def response(f,receiver,w,source,axis,order):
    """Return one force per source sample. Use the same assignment on both ends."""
    grid,start = spread(receiver,w,order)
    t = (order+1)//2
    low = np.floor(source.min(axis=0)).astype(int)-t
    high = np.floor(source.max(axis=0)).astype(int)+t+1
    values = block(f,low-start-np.array(grid.shape)+1,high-start,axis)
    reduced = fftconvolve(values,grid,mode="valid")
    return map_coordinates(reduced,(source-low).T,order=order,prefilter=False,mode="constant")


def frame(name):
    if name=="base":
        return np.eye(3),np.zeros(3)
    if name=="shift":
        return np.eye(3),np.array([.37,.19,.41])
    if name=="turn":
        return np.array([[1,2,2],[2,1,-2],[-2,2,-1]],dtype=float)/3,np.zeros(3)
    raise ValueError(name)
