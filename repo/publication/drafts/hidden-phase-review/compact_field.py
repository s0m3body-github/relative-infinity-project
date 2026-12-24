"""Prospective compact Thirring evolution. NumPy, SciPy, Numba.

Laboratory x and t. Project signs for both fields. The complex channel is
a diagnostic only. All coding scores use normalized intensity apertures.
"""
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.fft import fft, ifft, fftfreq, next_fast_len
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

HERE = Path(__file__).parent
ROWS = {r["j"]:r for r in json.loads((HERE/"data/outgoing.json").read_text())["rows"]}
TIMES = (400,800,1600,3200,6400)
UNIFORM = [13+i/16 for i in range(33)]
NEAR = sorted({14+s*4.**-k for k in range(9) for s in (-1,1)} - set(UNIFORM))
PANEL = UNIFORM+NEAR
MESH = [(4,8),(6,12),(8,16),(6,16)]
VARIANTS = ("corrected","prior","without_zero","bare")
G = 1/(2-2**(1/3))


def validate(rows):
    if len(rows)!=12:
        raise ValueError("calibration grid")
    limits = dict(reversal=1e-10,charge=1e-9,reflection=1e-10,
                  agreement=1e-9,exact=5e-4,linear=2e-10)
    errors = {key:max(r[key] for r in rows) for key in limits}
    return dict(maxima=errors,limits=limits,passed=all(errors[k]<lim for k,lim in limits.items()))


def grid(t,n):
    half = next_fast_len((t+48)*n)
    return np.arange(-half,half)/n


def initial(x,n,j):
    def bump(x):
        d = 1-(x/4)**2
        f = np.zeros_like(d)
        f[d>0] = np.exp(-1/d[d>0])
        return f
    core = bump(x)
    u = core+.5*np.exp(1j*np.pi*j/16)*(bump(x-12)+bump(x+12))
    return u*np.sqrt(.8*n/np.dot(core,core))


def mirror(a):
    return np.roll(a[::-1],1)


def factors(m,n,t):
    k = 2*np.pi*fftfreq(m,1/n)
    # Symmetric spatial differentiation sets the unpaired Nyquist wave to zero.
    k[m//2] = 0.
    w = np.hypot(1.,k)
    s = -1j*np.sin(t*w)/w
    return np.cos(t*w)+k*s,s


def linear(u,v,op):
    a,b = op
    x,y = fft(u),fft(v)
    return ifft(a*x+b*y),ifft(b*x+a.conj()*y)


def full(u,v,n,dt,count):
    # Independent two-component form, explicit half kicks at each end.
    coeff = [G,1-2*G,G]
    ops = [factors(len(u),n,g*dt) for g in coeff]
    for _ in range(count):
        for g,op in zip(coeff,ops):
            z = .5j*dt*g
            u,v = u*np.exp(z*abs(v)**2),v*np.exp(z*abs(u)**2)
            u,v = linear(u,v,op)
            u,v = u*np.exp(z*abs(v)**2),v*np.exp(z*abs(u)**2)
    return u,v


@njit
def kick(u,c):
    for i in range(len(u)//2+1):
        j = len(u)-i if i else 0
        a,b = u[i],u[j]
        x = c*(b.real*b.real+b.imag*b.imag)
        y = c*(a.real*a.real+a.imag*a.imag)
        u[i] = a*complex(np.cos(x),np.sin(x))
        u[j] = b*complex(np.cos(y),np.sin(y))


@njit
def couple(x,f,g):
    for i in range(len(x)//2+1):
        j = len(x)-i if i else 0
        a,b = x[i],x[j]
        x[i] = a*f[i]+b*g[i]
        x[j] = b*f[j]+a*g[j]


def propagate(u,n,dt,count):
    if count<=0:
        raise ValueError("step count")
    u = u.copy()
    p = factors(len(u),n,G*dt)
    q = factors(len(u),n,(1-2*G)*dt)
    kick(u,G*dt/2)
    for i in range(count):
        for op,coeff in ((p,(1-G)/2),(q,(1-G)/2),(p,G if i+1<count else G/2)):
            x = fft(u,overwrite_x=True)
            couple(x,*op)
            u = ifft(x,overwrite_x=True)
            kick(u,coeff*dt)
    return u


def wave(x,t,r,variant="corrected"):
    a,h = r["a"],r["h"]
    shift = r["shift"+("_"+variant if variant in ("prior","bare") else "")]
    phase = r["phase"+("_"+variant if variant!="corrected" else "")]
    y = x-r["b"]*t-shift
    scale = np.sin(a)*np.exp(1j*(phase-r["rate"]*t+r["carrier"]*y))
    return np.array([scale*np.exp(h/2)/np.cosh(r["kappa"]*y-.5j*a),
                     scale*np.exp(-h/2)/np.cosh(r["kappa"]*y+.5j*a)])


def calibrate(index,level):
    n,m = MESH[level]
    x = grid(40,n)
    j,h = ((13.5,-.08),(14.,0.),(14.5,.08))[index]
    r = dict(ROWS[j],a=.25,h=h,b=np.tanh(h),shift=3.75,phase=.41,
             carrier=np.sinh(h)*np.cos(.25),rate=np.cos(.25)/np.cosh(h),
             kappa=np.sin(.25)*np.cosh(h))
    u,v = full(*wave(x,0,r),n,1/m,32*m)
    exact = float(abs(np.array([u,v])-wave(x,32,r)).max())
    z = initial(x,n,j)
    a,b = full(z,z,n,1/m,16*m)
    c = propagate(z,n,1/m,16*m)
    rev = propagate(c,n,-1/m,16*m)
    # Two independent elapsed-time factors should compose to the same linear map.
    f = linear(z,z,factors(len(x),n,32))
    g = linear(*linear(z,z,factors(len(x),n,13)),factors(len(x),n,19))
    return dict(j=j,n=n,m=m,exact=exact,agreement=float(abs(a-c).max()),
                reflection=float(abs(a-mirror(b)).max()),reversal=float(abs(z-rev).max()),
                charge=float(abs(2*np.vdot(c,c).real/n-2.4)),
                linear=float(abs(np.array(f)-np.array(g)).max()))


def diagnostics(x,state,n,t,r,law):
    den = (abs(state)**2).sum(axis=0)
    total = float(np.sum(den)/n)
    tail = cumulative_simpson(den,dx=1/n,initial=0)
    F = CubicSpline(x,tail)
    def read(X):
        return (F(X+12)-F(X-12))/2.4
    array = np.arange((4*t+1199)//1200,11*t//1200+1)*12
    center = r["b"]*t+r["shift"]
    obs = dict(charge=total,edge=float(den[abs(x)>t+32].sum()/n),
               mirror=float(abs(state[0]-mirror(state[1])).max()),
               fixed=float(read(0.)),moving=float(read(ROWS[14.]["b"]*t)),
               array=read(array).tolist(),sites=array.tolist(),matched=float(read(r["b"]*t)))
    if law=="linear":
        return obs
    # From the forecast centre to +infinity the wave contributes 2a.
    # This observable is separate from all finite aperture scores.
    obs.update(tail_error=float(tail[-1]-F(center)-2*r["a"]-r["tail_charge"]),
               matched_error=obs["matched"]-r["zero_offset"])
    cone = (x>=.04*t)&(x<=.11*t)
    local = abs(x-center)<=6
    peak = np.flatnonzero(cone)[np.argmax(den[cone])]
    y = den[peak-1:peak+2]
    xp = x[peak]+.5*(y[0]-y[2])/(y[0]+y[2]-2*y[1])/n
    obs["peak_error"] = float(xp-center)
    obs["cone_error"] = float(abs(state[:,cone]-wave(x[cone],t,r)).max())
    ref = state[:,local]
    for label in VARIANTS:
        predicted = wave(x[local],t,r,label)
        obs[label] = dict(phase=float(np.angle(np.vdot(predicted,ref))),
                          sup=float(abs(predicted-ref).max()),
                          l2=float(np.linalg.norm(predicted-ref)/np.linalg.norm(ref)))
    return obs


def history(index,level,times=TIMES):
    n,m = MESH[level]
    j = PANEL[index]
    now,u = 0,None
    records = []
    for t in times:
        x = grid(t,n)
        z = initial(x,n,j)
        if u is None:
            u = z
        else:
            u = np.pad(u,(len(z)-len(u))//2)
        u = propagate(u,n,1/m,(t-now)*m)
        now = t
        records.append(dict(time=t,deadline=1.11*t+12,length=len(x),
            thirring=diagnostics(x,np.array([u,mirror(u)]),n,t,ROWS[j],"thirring"),
            linear=diagnostics(x,np.array(linear(z,z,factors(len(x),n,t))),n,t,ROWS[j],"linear")))
    return dict(j=j,n=n,m=m,records=records)
