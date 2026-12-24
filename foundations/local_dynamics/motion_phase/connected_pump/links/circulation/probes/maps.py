"""Match finite tube state maps on occupied modes and compare currents and images."""
import math
import numpy as np
from scipy.fft import dst
from .... import pump
from ..tube import camera, evolve

# Per-ms split-step resolution, maximum return step, and thermal subspace.
GRIDS = {"pilot": (16,16,40,360,.32), "coarse":(20,24,48,640,.32),
         "middle":(32,24,48,1024,.32), "time":(32,24,48,2048,.16),
         "fine":(48,24,48,2048,.16), "short":(20,24,48,1280,.08),
         "wide":(32,32,64,1024,.32), "tight":(32,24,48,4096,.08),
         "fineTime":(48,24,48,4096,.08), "s64":(64,24,48,4096,.16),
         "s96":(96,24,48,8192,.16), "s128":(128,24,48,12288,.16)}


def grid(name):
    return dict(zip(("n","r","keep","per","limit"), GRIDS[name]))


def path(ms, loc, wait, sign):
    if (sign not in (-1,1) or loc not in range(21) or min(ms,wait)<0
            or (wait>0 and loc==0)):
        raise ValueError("unregistered drive")
    segments = []
    for i in range(1,21):
        segments.append((sign*(i-1)/20, sign*i/20, ms/20))
        if i==loc and wait:
            segments.append((sign*i/20, sign*i/20, wait))
    return segments


def launch(modes, energies, dt):
    angle = np.arcsin(dt*energies)
    z = modes*(np.exp(-.5j*angle)/np.sqrt(np.cos(angle)))
    return np.ascontiguousarray(z.conj()), np.ascontiguousarray(z)


def distance(a,b):
    # Occupied-input Hilbert-Schmidt distance after one common phase rotation.
    overlap = np.vdot(a,b)
    return float(np.linalg.norm(a-b*np.exp(-1j*np.angle(overlap)))/np.linalg.norm(a))


def _steps(old, now, diagonal, co, si, link, cs, sn):
    current = 0.
    mid = old.shape[0]//2
    for step in range(len(cs)):
        for k in range(now.shape[1]):
            current += .5*link*((now[mid-1,k].conjugate()*now[mid,k]).imag+
                                  (now[mid,k].conjugate()*now[mid+1,k]).imag)
        for j in range(len(diagonal)):
            v = diagonal[j]+co[j]*cs[step]+si[j]*sn[step]
            for k in range(old.shape[1]):
                old[j+1,k] += 1j*(v*now[j+1,k]+link*(now[j,k]+now[j+2,k]))
        old,now = now,old
    return current


def _numpy_steps(old, now, diagonal, co, si, link, cs, sn):
    current = 0.
    mid = len(old)//2
    for c,s in zip(cs,sn):
        current += .5*link*(np.vdot(now[mid-1],now[mid]).imag+np.vdot(now[mid],now[mid+1]).imag)
        v = diagonal+co*c+si*s
        old[1:-1] += 1j*(v[:,None]*now[1:-1]+link*(now[:-2]+now[2:]))
        old,now = now,old
    return current


steps = evolve.njit(_steps) if evolve.njit is not None else _numpy_steps


def phase(a,b,base_t,duration,count,noise=None):
    f = (np.arange(count)+.5)/count
    phi = a+(b-a)*f
    if noise is not None:
        # Phase in units of pi. Bounded and zero at the drive endpoints.
        phi += .007*np.sin(np.pi*phi)**2*np.sin(2*np.pi*(base_t+duration*f)+noise)
    return phi


def setup(ms, wait, cfg, offset, depths=(30.,30.)):
    n,r,k = cfg["n"],cfg["r"],cfg["keep"]
    x,t,s,l = evolve.mesh(n,r,.15,depths)
    E,U,W = evolve.initial(t+s+l,n,k)
    w = W.mean(0)
    # Equal counts of N=10 and N=20 tubes. One density matrix for both laws.
    u = U*np.sqrt(w[:k]/w[:k].sum())
    J = (n/np.pi)**2
    static = t+s+offset
    bound = max(4*J+max(t)+10., sum(depths))
    tick = .025
    L = 2*math.ceil(tick*pump.RATE*bound/(2*cfg["limit"]))
    R = math.ceil(tick*cfg["per"])
    for duration in (ms/20,wait):
        if abs(duration/tick-round(duration/tick))>1.e-8:
            raise ValueError("inexact time grid")
    dt = tick*pump.RATE/L
    dtw = tick*pump.RATE/R
    freq = 4*J*np.sin(np.pi*np.arange(1,len(x)+1)/(2*(len(x)+1)))**2
    a,b = launch(u,E[:k]+offset,dt)
    return dict(n=n,r=r,x=x,static=static,trap=t,J=J,depths=depths,offset=offset,
                tail=float(w[k:].sum()/w.sum()),dt=dt,dtw=dtw,L=L,R=R,tick=tick,
                old=np.pad(a,((1,1),(0,0))),now=np.pad(b,((1,1),(0,0))),
                wave=np.ascontiguousarray(u.T,complex),kin=np.exp(-1j*dtw*freq),
                diagonal=-2*dt*(2*J+static-depths[1]/2),
                co=dt*depths[1]*np.cos(2*np.pi*x),si=dt*depths[1]*np.sin(2*np.pi*x))


def advance(z,a,b,duration,elapsed,noise=None):
    nt = round(duration/z["tick"])
    f = phase(a,b,elapsed,duration,nt*z["L"],noise)
    flux = steps(z["old"],z["now"],z["diagonal"],z["co"],z["si"],2*z["dt"]*z["J"],
                 np.cos(2*np.pi*f),np.sin(2*np.pi*f))
    psi = z["wave"]
    for h in phase(a,b,elapsed,duration,nt*z["R"],noise):
        v = z["static"]-z["depths"][1]*np.cos(np.pi*(z["x"]-h))**2
        half = np.exp(-.5j*z["dtw"]*v)
        psi *= half
        psi = dst(psi,type=1,norm="ortho",overwrite_x=True)
        psi *= z["kin"]
        psi = dst(psi,type=1,norm="ortho",overwrite_x=True)
        psi *= half
    z["wave"] = psi
    return flux


def bands(z, phi):
    # Remove the trap for the band-mapping operation only. One left wall at zero.
    n,r = z["n"],z["r"]
    k = np.arange(2*r)*np.pi/r
    pos = np.arange(n)/n
    s,l = z["depths"]
    v = -s*np.cos(2*np.pi*pos)**2-l*np.cos(np.pi*(pos-phi))**2
    J = z["J"]
    H = np.diag(v+2*J)-J*(np.eye(n,k=1)+np.eye(n,k=-1))
    H = np.tile(H.astype(complex),(len(k),1,1))
    H[:,-1,0] = -J*np.exp(1j*k)
    H[:,0,-1] = H[:,-1,0].conj()
    E,B = np.linalg.eigh(H)
    return B[:,:,:2].conj().transpose(0,2,1),float((E[:,1]-E[:,0]).min())


def pop(z,proj,psi):
    a = np.pad(psi,((1,0),(0,0))).reshape(2*z["r"],z["n"],-1)
    return np.sum(abs(proj@np.fft.fft(a,axis=0,norm="ortho"))**2,axis=(0,2))


def capture(z, phi, initial=None):
    B,gap = bands(z,phi)
    q = z["wave"].T
    a,b = z["old"][1:-1],z["now"][1:-1]
    packet = dict(map_error=distance(q,(a+b)*.5),gap=gap)
    x = z["x"]
    for label,first,last in (("local",a,b),("wave",q,q)):
        density = .5*(np.sum(abs(first)**2,axis=1)+np.sum(abs(last)**2,axis=1))
        action = (first.conj()*last).real.sum(1)
        total = float(action.sum())
        occ = .5*(pop(z,B,first)+pop(z,B,last))/density.sum()
        start = initial[label] if initial is not None else None
        fit = camera.fit(camera.project(x,np.stack([density,density]),3.,0.))
        # Average the two central cuts to treat a point on the cut symmetrically.
        here = dict(right=float((.5+.5*np.sign(x))@action),
                    cells=float(np.sign(x)@((np.floor(abs(x)+.5)+np.ceil(abs(x)-.5))*.5*action)),
                    center=float(x@density/density.sum()),pixel=fit["fitted_centres_px"][-1]/camera.PIXEL)
        packet[label] = dict(**here, band0=float(occ[0]),band1=float(occ[1]),
                    action=total,signal=float(density.sum()),width=fit["width_px"],
                    edge=float(density[abs(x)>z["r"]-2].sum()))
        for new,old in (("camera","pixel"),("centroid","center"),("boundary","right"),("cell_flux","cells")):
            packet[label][new] = here[old]-(start or here)[old]
    return packet


def run(ms,loc,wait,sign,offset,cfg):
    z = setup(ms,wait,cfg,offset)
    base = capture(z,0.)
    elapsed = flux = error = cut = 0.
    trace = []
    for a,b,duration in path(ms,loc,wait,sign):
        flux += advance(z,a,b,duration,elapsed)
        elapsed += duration
        row = capture(z,b,base)
        cut = max(cut,abs(flux-row["local"]["boundary"]))
        error = max(error,*(abs(row[k]["action"]-1.) for k in ("local","wave")))
        trace.append(dict(row,ms=elapsed,phi=b,hold=a==b))
    if max(cut,error)>1.e-7:
        raise ArithmeticError("lost flux or action")
    return dict(first=base,trace=trace,last=trace[-1],max_action_error=error,cut_error=cut,
                dt=z["dt"],dtw=z["dtw"],tail=z["tail"])
