"""Fixed local transitions. Inputs are mode amplitudes, never phase labels or target rows."""
from math import comb, sqrt, pi
import numpy as np


def prepare(index):
    """Three wells ordered by location. This is the sole phase-dependent preparation."""
    z = np.exp(1j*index*pi/128)/sqrt(6)
    return np.array([z,sqrt(2/3),z])


def collect(signal):
    # The internal bus labels L and R distinguish the two paths at site zero.
    wells = np.zeros((2,25),complex)
    wells[0,0],wells[1,24] = signal[0],signal[2]
    for lane,start,step in ((0,0,1),(1,24,-1)):
        for j in range(start,12,step):
            wells[lane,j],wells[lane,j+step] = wells[lane,j+step],wells[lane,j]
    a,b = wells[:,12]
    return np.array([signal[1],(a+b)/sqrt(2),(a-b)/sqrt(2)])


def fock(signal,n):
    c,o,dark = collect(signal)
    if abs(dark)>1e-13 or abs(abs(c)**2+abs(o)**2-1)>1e-12:
        raise ValueError("This solver restricts to symmetric outer preparations")
    return np.array([sqrt(comb(n,k))*c**(n-k)*o**k for k in range(n+1)])


def capture(state,n,inverse=False,law="shift",gain=1.):
    """Each pointer increment exchanges one outer quantum for one central quantum."""
    if law not in ("shift","boson"):
        raise ValueError("Unknown exchange")
    k = np.arange(1,n+1)
    h = np.sqrt(k*(n+1-k)/n) if law=="boson" else np.ones(n)
    t = (.5*pi*gain*(-1 if inverse else 1)*h).reshape((n,)+(1,)*(state.ndim-2))
    c,s = np.cos(t),np.sin(t)
    out = state.copy()
    for j in (reversed(range(n)) if inverse else range(n)):
        a,b = out[1:,j].copy(),out[:-1,j+1].copy()
        out[1:,j],out[:-1,j+1] = c*a-s*b,s*a+c*b
    return out


def mix(state,chip,inverse=False):
    """Axis 1 is the pointer. The other axes are unobserved by the mixers."""
    x = state.copy()
    p = chip.phases.reshape((-1,)+(1,)*(x.ndim-2))
    if not inverse:
        x *= p
    for i,c,s in (reversed(chip.layers) if inverse else chip.layers):
        if inverse:
            c,s = c.conj(),-s
        c = c.reshape((-1,)+(1,)*(x.ndim-2))
        s = s.reshape(c.shape)
        a,b = x[:,i],x[:,i+1]
        x[:,i],x[:,i+1] = c*a-s.conj()*b,s*a+c.conj()*b
    return x*p.conj() if inverse else x


def outgoing(chip,signal,law="shift",gain=1.):
    data = fock(signal,chip.n)
    blank = np.zeros((chip.n+1,len(chip.phases)),complex)
    blank[:,0] = data
    state = capture(blank,chip.n,law=law,gain=gain)
    residual = float(np.sum(abs(state[1:])**2))
    return data,mix(state,chip),residual


def mark(state,chip,angle):
    """At a link end, only the co-located station's blank and occupied rails mix."""
    y = state.copy()
    for j,x in enumerate(chip.stations,1):
        ids = chip.route[-1]==x
        a,b = y[:,ids,0],y[:,ids,j]
        y[:,ids,0] = np.cos(angle)*a-np.sin(angle)*b
        y[:,ids,j] = np.sin(angle)*a+np.cos(angle)*b
    return y


def trial(chip,signal,record="keep",law="shift",gain=1.):
    angle = dict(keep=pi/2,undo=pi/2,off=0.,partial=pi/4)[record]
    data,x,left = outgoing(chip,signal,law,gain)
    positions = [float(np.sum(abs(x[:,chip.route[-1]==a])**2)) for a in chip.stations]
    tags = np.zeros((*x.shape,len(chip.stations)+1),complex)
    tags[:,:,0] = x
    tags = mark(tags,chip,angle)
    read = np.sum(abs(tags[:,:,1:])**2,axis=(0,1))
    if record=="undo":
        tags = mark(tags,chip,-angle)
    unmix = mix(tags,chip,True)
    y = capture(unmix,chip.n,True,law,gain)
    # Subsequent splitter and swaps invert the identical incoming isometry.
    # Overlaps in its input image are unchanged, so project before these permutations.
    retained = np.sum(abs(y[:,:,1:])**2,axis=(0,1))
    weight = 0. if record=="undo" else np.sin(angle)**2
    overlap = float(np.sum(abs(data.conj()@y[:,0])**2))
    source_only = float(np.sum(abs(np.tensordot(data.conj(),y,axes=1))**2))
    return dict(positions=positions,read=read.tolist(),retained=retained.tolist(),
                prediction=float(1-weight+weight*np.dot(positions,positions)),overlap=overlap,
                blank_color=float(np.sum(abs(y[:,0])**2)),source=source_only,
                norm=float(np.sum(abs(y)**2)),uncaptured=left)
