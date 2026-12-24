"""An autonomous common scale with initially moving and potential-driven controls."""
from . import scheduled, field_fall as f
from rip_queue.data import sha
from types import SimpleNamespace
import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid

MU,ALPHA = .25,.15*.25
LOADS = dict(off=0.,light=.00003,dense=.0001)
PAIRS = dict(AB=(.60,.85),XY=f.ss.q.TYPES["XC"])
MODES = ("zero","displaced","rolling","coast","joint")


def free(kind,t):
    if kind=="displaced":
        return np.log(.9)*np.cos(t/128)
    if kind=="rolling":
        return np.log(np.cosh(t/384))
    return t/384 if kind=="coast" else 0.*t


def launch(pair,L,n,kind,kap):
    a = np.array(PAIRS[pair])
    nu = 1/384 if kind=="rolling" else 0. if kind=="coast" else 1/128
    start = free(kind,0.)
    joint = kind=="joint"
    x = np.arange(L*4+1)/8
    u = np.array([f.c.profile(x,k,np.exp(start),1.)[0] for k in a])
    guess = np.vstack((u.real,u.imag,cumulative_trapezoid(abs(u)**2,x,axis=1,initial=0.),
                       np.zeros((4,len(x)))))
    guess[6] = -.22*np.exp(-MU*x)
    guess[8] = start
    def rhs(x,y,w):
        A,B = y[:2],y[2:4]
        h,p,b,v = y[6:]
        m,D = np.exp(h+b),A*A+B*B
        src = 2*m*(A*A-B*B).sum(axis=0)
        V = MU**2*np.exp(2*b)
        last = nu**2*b+kap*(src+V*h*h/ALPHA) if joint else np.zeros_like(v)
        return np.vstack((-B*(m+w[:,None]+D),A*(w[:,None]-m+D),D,p,V*h+ALPHA*src,v,last))
    def bc(l,r,w):
        return np.r_[l[2:6],r[2:4],r[4:6]-a,l[7],r[7],l[9],r[9] if joint else l[8]-start]
    sol = solve_bvp(rhs,bc,x,guess,p=.8*np.cos(a),tol=2.e-9,max_nodes=25000)
    if not sol.success or min(sol.p)<=0:
        raise ArithmeticError(sol.message)
    x = np.arange(-L*n//2,L*n//2)/n
    y = sol.sol(abs(x))
    u = y[:2]+1j*y[2:4]*np.sign(x)
    h = y[[6,8]].copy()
    v = np.zeros_like(h)
    if kind=="coast":
        v[1] = 1/384
    return SimpleNamespace(z=np.stack((u,u.conj()),axis=1),h=h,v=v,nu=nu,kap=kap,
                           rolling=kind=="rolling",w=sol.p)


def step(a,n,k):
    f.steps(a.z,a.h,a.v,n,k,MU**2,ALPHA,a.nu**2,a.kap,2,1,a.rolling,getattr(a,"rising",False))


def energy(a,n):
    h,b = a.h
    r,s = a.v
    hp,bp = f.c.motion.derivative(a.h,1/n)
    m = np.exp(h+b)
    E = sum(f.c.motion.fields(z,1/n,0.,m)["E"] for z in a.z)
    E += .5*(r*r+hp*hp+MU**2*np.exp(2*b)*h*h)/ALPHA
    U = np.exp(2*b) if getattr(a,"rising",False) else np.exp(-2*b) if a.rolling else b*b
    E += .5*(s*s+bp*bp+a.nu**2*U)/a.kap
    return float(np.sum(E)/n)


def readings(t,y,L):
    sends = np.arange(0.,t[-1]-2*L+.1,16.)
    def sample(k,dt):
        return np.interp(sends+dt,t,y[k])
    radar = (sample(0,2*L)-sample(0,0))/(4*np.pi)
    c = np.diff(sample(1,0))/np.diff(sample(0,0))
    return dict(radar=radar.tolist(),phase=sample(0,0).tolist(),
                growth=float(radar[-1]/radar[0]-1),early=float(radar[4]/radar[0]-1),
                late=float(radar[-1]/radar[-5]-1),minimum=float(np.min(np.diff(radar)/radar[:-1])),
                ppm=(1.e6*(c/c[0]-1)).tolist())


def trial(key,duration=576,reader=None):
    pair,size,kind,load,n = key.split("_")
    L,n = int(size),int(n)
    a = launch(pair,L,n,kind,LOADS[load])
    t = np.arange(duration*4+1)/4
    E = energy(a,n) if a.kap else None
    Q = np.sum(abs(a.z)**2,axis=(1,2))/n
    charge,drift = 0.,0.
    taps,mean,speed,spread = [],[],[],[]
    for i in range(len(t)):
        if i:
            step(a,n,n//4)
        taps.append(a.z[:,:,len(a.h[0])//2].sum(axis=1))
        if i%64==0:
            mean.append(float(a.h[1].mean()))
            speed.append(float(a.v[1].mean()))
            spread.append(float(np.ptp(a.h[1])))
            charge = max(charge,float(max(abs(np.sum(abs(a.z)**2,axis=(1,2))/n-Q))))
            if E:
                drift = max(drift,abs(energy(a,n)/E-1))
    phase = -np.unwrap(np.angle(np.array(taps).T),axis=1)
    if reader is not None:
        return dict(**reader(t,phase[0],abs(np.array(taps)[:,0]),L),
                    charge=charge,energy=drift,velocity=speed,mean=mean)
    result = readings(t,phase,L)
    if np.min(np.diff(phase[0]))<=0:
        raise ArithmeticError("nonmonotone reference phase")
    return dict(**result,charge=charge,energy=drift if E else None,w=a.w.tolist(),mean=mean,
                velocity=speed,spread=spread,vacuum=float(max(abs(mean-free(kind,t[::64])))) if not a.kap else None)


def reduce(rows,flags):
    panels,series,contrast = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        if v["charge"]>1.e-7 or (v["energy"] or 0.)>.01 or (v["vacuum"] or 0.)>1.e-5:
            flags.append(k+" control")
        tag,n = k.rsplit("_",1)
        panels.setdefault(tag,{})[n] = v
    for tag,q in panels.items():
        if len(q)!=3:
            flags.append(tag+" mesh")
            continue
        o = series[tag] = {}
        for field in ("early","growth","late","minimum","mean","velocity","radar","ppm","phase"):
            a,b,c = (np.asarray(q[n][field]) for n in ("8","16","32"))
            low,last = (4*b-a)/3,(4*c-b)/3
            o[field] = dict(limit=last.tolist(),gap=float(np.max(abs(low-last))),mesh=float(np.max(abs(c-last))))
    for pair in PAIRS:
        for L in (48,96):
            for load in ("light","dense"):
                tag = pair+"_"+str(L)+"_"
                if not all(tag+k+"_"+l in series for k in MODES[:-1] for l in ("off",load)):
                    continue
                panel = contrast[tag+load] = {}
                for field in ("early","growth","late","radar"):
                    def read(k,l):
                        return np.asarray(series[tag+k+"_"+l][field]["limit"])
                    delta = {k:read(k,load)-read(k,"off") for k in MODES[:-1]}
                    delta["interaction"] = delta["displaced"]-delta["zero"]
                    panel[field] = {k:v.tolist() for k,v in delta.items()}
    return dict(series=series,contrast=contrast)


if __name__=="__main__":
    scheduled.study("scale-release","scale_release",{k:sha(scheduled.AREA/k) for k in (
        "field_fall.py","second_scale.py","carrier.py","collective_forecast.md")},trial,reduce)
