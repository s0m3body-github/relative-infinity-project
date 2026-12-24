"""Return and torque from a common scalar pulse, with or without periodic images."""
from math import ceil
import numpy as np
from numba import njit
from .green import links,s


def radius(n,w):
    return 2*ceil(n/w)+16


@njit(inline="always")
def address(x,y,z):
    a = max(x,y,z)
    c = min(x,y,z)
    b = x+y+z-a-c
    return a*(a+1)*(a+2)//6+b*(b+1)//2+c


@njit(boundscheck=True)
def pulse(count,sites,r,links,weights):
    # Output is packed in descending coordinate order x >= y >= z >= 0.
    reach = (3*(count-2+r)+1)//2
    bound = max(r,reach)
    if sites:
        bound = min(bound,sites//2)
    width = bound+3
    # A requested separation can exceed half a small box. Fold it before lookup.
    k = np.arange(-3,max(width,r)+1)
    k = np.minimum(k%sites,(-k)%sites) if sites else np.abs(k)
    past = np.zeros(address(width,width,width)+1)
    now = np.zeros_like(past)
    now[0] = 1.
    out = np.zeros((count,address(r,r,r)+1))
    read = np.empty(out.shape[1],dtype=np.int64)
    for x in range(r+1):
        for y in range(x+1):
            for z in range(y+1):
                read[address(x,y,z)] = address(k[x+3],k[y+3],k[z+3])
    for j in range(1,count):
        out[j] = now[read]
        if j==count-1:
            break
        limit = min(3*j,3*(count-2-j+r))
        for x in range(min(limit,bound)+1):
            for y in range(min(x,limit-x)+1):
                for z in range(min(y,limit-x-y)+1):
                    i = address(x,y,z)
                    u = 2*now[i]-past[i]
                    for h in range(len(weights)):
                        a = k[x+3+links[h,0]]
                        b = k[y+3+links[h,1]]
                        c = k[z+3+links[h,2]]
                        u += weights[h]*now[address(a,b,c)]
                    past[i] = u
        past,now = now,past
    return out


def propagator(n,step,L,r):
    a = s.c.TIMES[step]
    count = s.t.r.cycle_weights(n,a).shape[1]
    stencil = links.stencil(s.c.ALPHA)
    return pulse(count,n*L,r,np.array(list(stencil)),np.array(list(stencil.values()),float)/a**2)


def transform(history,r):
    """Cosine transform of the measured pulse, restricted to short separations."""
    i,j,k,_ = s.t.indices(2*r)
    out = np.empty_like(history)
    group = s.groups(2*r)[:r+1,:r+1,:]
    for start in range(0,len(history),8):
        v = history[start:start+8,group]
        for axis in (1,2,3):
            v = np.fft.hfft(v,n=2*r,axis=axis).take(np.arange(r+1),axis=axis)
        out[start:start+8] = v[:,i,j,k]
    return out


def weights(n,w,shape,pl,normal):
    # The compact transform has physical side m/n, unlike the propagation grid.
    m = 2*radius(n,w)
    bank = s.bank(m,w*m/n,shape,pl,normal)
    L = m/n
    lam,d,o = bank["modes"]
    P = np.array([d,o])*lam**2/L**7
    Z = bank["Z"]/np.array([L**7,L**5,L**3])[None,:,None,None,None]
    return np.vstack((P,Z.reshape(-1,len(lam))))


def kernels(weight,step,n,history):
    z = (history@weight.T)/(s.c.TIMES[step]*n)**2
    return z[:,:2].T,z[:,2:].reshape(-1,4,3,2,2)


def measure(n,step,mass,pair,field,installed):
    """Seven launches in the same held field for a specified installed calibration."""
    P,K = pair
    dt = 1/(n*s.c.TIMES[step])
    inertia = mass-installed["B"]
    if min(inertia)<=0:
        raise ArithmeticError("nonpositive inertia")
    w = s.t.OMEGA
    q0,kick = s.t.starts().transpose(1,0,2)
    offset = (field["C0"]-installed["C0"])@q0
    q = np.zeros((len(K)+1,)+q0.shape)
    q[0] = q0
    v,acc,Q = np.zeros((3,len(K),*q0.shape))
    for j in range(len(K)):
        Q[j] = q[j]-q0
        force = -mass*w*w*q[j]-installed["D"][:,None]*Q[j]+offset
        if j:
            force += np.einsum("it,tip->ip",P[:,1:j+1],Q[j-1::-1])
        else:
            force += mass*w*kick/dt
        acc[j] = force/inertia[:,None]
        v[j] = v[j-1]+dt*acc[j] if j else dt*acc[j]
        q[j+1] = q[j]+dt*v[j]
    q = q[:-1]
    incoming = np.zeros_like(v)
    incoming[1:] = v[:-1]
    F = np.stack((q,-incoming,acc),axis=1)
    drive = F.copy()
    drive[:,0] = Q
    history = np.zeros((len(q),4,3,*q0.shape))
    history[:,0,0] = field["H"].T@q0
    history[:,3,0] = (field["adjusted"]-field["H"]).T@q0
    for j in range(1,len(q)):
        history[j] += np.einsum("ticab,tcap->icbp",K[1:j+1],drive[j-1::-1])
    scale = dt/(mass*w)
    terms = np.cumsum(np.einsum("ticbp,tcbp->tip",history,F)*scale,axis=0)
    static = -np.cumsum(s.cross_rate(q,installed["C0"])+
                        s.cross_rate(incoming,installed["C1"]),axis=0)*scale
    curves = []
    for rule in range(4):
        spin = terms[:,1+rule%2]
        source = terms[:,0]+spin
        if rule>=2:
            source += terms[:,3]
        curves.append(np.stack((source,static,spin,source+static),axis=-1))
    return q,v,acc,np.array(curves)
