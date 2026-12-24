"""Track finite-aperture cores of a compact three-packet release, including a linear control."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import integrals as g, stream

SOURCE = Path(stream.__file__)
LAWS = ["0","1","linear","0.125","0.5"]
PHASES = [str(j) for j in (0,16,8,24)]+[str(j) for j in range(32) if j%8]
GRID = dict(separation=["12","10","16"],phase=PHASES,law=LAWS,resolution=["16","32","64"])
BENCH = dict(separation=["12"],phase=["0","16"],law=LAWS[:3],resolution=["16","32","64"])
TRACKS = ("centre","left","right")


def archive():
    return dict(code=sha(Path(__file__)),kernel=sha(SOURCE),integrals=g.archive())


def advance(z,n,law,steps,support):
    if z.dtype!=np.complex128 or not z.flags.c_contiguous or z.shape[0]!=2:
        raise TypeError("two contiguous channels required")
    stream.evolve(z,n,-1. if law=="linear" else float(law),steps,support)


def start(x,n,sep,j):
    def packet(t):
        b = 1-(t/4.)**2
        y = np.zeros_like(t)
        y[b>0] = np.exp(-1/b[b>0])
        return y
    u = packet(x)
    f = u+.5*np.exp(1j*np.pi*j/16)*(packet(x-sep)+packet(x+sep))
    return np.sqrt(.8*n/np.dot(u,u))*np.array([f,f])


def fields(z,n,law):
    r = g.densities(z,n,0. if law=="linear" else float(law))
    if law=="linear":
        r["E"] += abs(z[0]*z[1])**2
    return r


def peaks(x,z,n):
    y = (z.real**2+z.imag**2).sum(axis=0)
    ind = np.nonzero((y[1:-1]>=y[2:]) & (y[1:-1]>y[:-2]) & (y[1:-1]>1.e-9))[0]+1
    ind = ind[np.argsort(-y[ind])]
    out = []
    for i in ind[:24]:
        if i<2 or i>=len(x)-2:
            continue
        off = .5*(y[i+1]-y[i-1])/(2*y[i]-y[i+1]-y[i-1])
        pos = x[i]+off/n
        left = np.flatnonzero(y[:i]<.5*y[i])
        right = np.flatnonzero(y[i+1:]<.5*y[i])
        if not len(left) or not len(right):
            continue
        l,r = left[-1],i+1+right[0]
        lo = l+(.5*y[i]-y[l])/(y[l+1]-y[l])
        hi = r-(.5*y[i]-y[r])/(y[r-1]-y[r])
        value = g.m.clock(x,z,pos).sum()
        out.append((float(pos),float(y[i]),float(np.angle(value)),float((hi-lo)/n),float(abs(value))))
    return out


def follow(x,z,n,law,density,trace,side):
    def keep(p):
        return abs(p[0])<8 if side=="centre" else (p[0]<-12 if side=="left" else p[0]>12)
    last = next((p for p in trace[-1] if keep(p)),None)
    if last is None:
        return None
    path = [last]
    for options in trace[-2::-1]:
        expect = path[-1][0] if len(path)==1 else 2*path[-1][0]-path[-2][0]
        if not options:
            break
        hit = min(options,key=lambda p:abs(p[0]-expect))
        if abs(hit[0]-path[-1][0])>1.3 or abs(hit[0]-expect)>1.3:
            break
        path.append(hit)
    pos = last[0]
    info = dict(centre=pos,peak=last[1],width=last[3],samples=len(path))
    for L,tag in ((12,"small"),(20,"large")):
        mask = abs(x-pos)<=L
        def integral(a):
            # Piecewise linear integral with moving, subcell window edges.
            j,k = np.flatnonzero(mask)[[0,-1]]
            xx = np.r_[pos-L,x[j:k+1],pos+L]
            yy = np.r_[np.interp(pos-L,x[j-1:j+1],a[j-1:j+1]),a[j:k+1],
                       np.interp(pos+L,x[k:k+2],a[k:k+2])]
            return float(.5*np.dot(np.diff(xx),yy[1:]+yy[:-1]))
        info[tag] = {k:integral(density[k]) for k in ("Q","P","E")}
    Q,E,P = (info["large"][k] for k in ("Q","E","P"))
    info.update(mass=float(np.sqrt(E**2-P**2)) if E>abs(P) else None,
                speed_EP=P/E if E>abs(P) else None)
    if len(path)<49:
        return info
    xp,level,ph,width,signal = np.array(path[::-1]).T
    t = np.arange(len(path))
    v,b = np.polyfit(t,xp,1)
    angle = -np.unwrap(ph)
    omega,c = np.polyfit(t,angle,1)
    info.update(velocity=float(v),rate=float(omega),width_slope=float(np.polyfit(t,width,1)[0]),
                phase_residual=float(max(abs(angle-omega*t-c))),min_signal=float(min(signal)),
                position_residual=float(max(abs(xp-v*t-b))))
    if abs(v)>=1.:
        return info
    G = float(1/np.sqrt(1-v*v))
    info["rest_rate"] = float(omega*G)
    if law=="linear" or not 1.e-6<Q<2*np.pi:
        return info
    e = float(law)
    a = g.angle(Q,e)
    target = g.rest(a,e)
    shape = g.wave(x[mask]-pos,a,G*v,e)
    info.update(overlap=g.m.overlap(shape,z[:,mask]),predicted_rate=target["frequency"],
                predicted_mass=target["E"],template_fraction=float(np.sum(abs(shape)**2)/(n*Q)))
    return info


def run(separation,phase,law,resolution,stop=800):
    sep,j,n = int(separation),int(phase),int(resolution)
    x = g.m.grid(n,stop+sep+30)
    z = start(x,n,sep,j)
    def account(r):
        return {key:float(np.sum(y)/n) for key,y in r.items()}
    a0 = account(fields(z,n,law))
    now = 0
    frames = []
    for t in range(200,stop+1,200):
        trace = []
        for sample in range(t-64,t+1):
            advance(z,n,law,(sample-now)*n,n*(now+sep+4)+1)
            now = sample
            trace.append(peaks(x,z,n))
        r = fields(z,n,law)
        total = account(r)
        a = r["Q"][abs(x)<=12]
        tracks = {side:follow(x,z,n,law,r,trace,side) for side in TRACKS}
        frames.append(dict(t=t,integrals=total,tracks=tracks,
            strongest=trace[-1][:6],fraction=float((np.sum(a)-.5*(a[0]+a[-1]))/n/a0["Q"]),
            symmetry=float(np.max(abs(z[0]-z[1,::-1]))),edge=float(np.sum(r["Q"][abs(x)>x[-1]-5])/n)))
    return dict(parameters=dict(separation=separation,phase=phase,law=law,resolution=resolution),
        inputs=archive(),initial=a0,frames=frames)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
