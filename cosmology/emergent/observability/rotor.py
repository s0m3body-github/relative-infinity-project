"""A local phase reference that can receive torque and drift between shots."""
import sys
import numpy as np
from rip_queue.data import sha
from . import aperture, bridge, local, selective_fd

AREA = local.AREA
METHODS = {**aperture.METHODS,"time":"fft_64_4_24"}
OFFSETS = (0,32,64,96,127,128)   # units of pi/256
INVERSE = (1,16,256)
SOURCES = ("rotor.py","rotor_score.py","test_rotor.py","rotor-forecast.md","public_rotor_push.json",
           "local.py","local_fd.py","bridge.py","selective_fd.py","aperture.py",
           "selective_results.json","test_selective.py","reference.py","test_reference.py")


def sources():
    return {f:sha(AREA/f) for f in SOURCES}


def basis(phi):
    z = np.exp(1j*phi)
    return lambda v: np.stack((-1j*z.conj()*v[1],1j*z*v[0]))


def coupling(u,v,phi):
    z = np.exp(1j*phi)
    a = u[0].conj()*v[1]*z.conj()
    b = u[1].conj()*v[0]*z
    return 2*(a-b).real, 2*(a+b).imag   # R and dR/dphi


class Model:
    def __init__(self,n,size,inverse,lam,fd):
        self.ops = local.Fourier(size,n)
        self.n = n
        self.b = inverse
        self.fd = fd
        self.args = (.5,1.,1.5,1.,lam)

    def totals(self,y):
        phi,ell = y[-2:]
        self.ops.orient = basis(phi)
        z = local.totals(y[:6],self.ops,*self.args)
        z["rotor"] = self.b*np.sum(ell**2)/(2*self.n)
        z["H"] += z["rotor"]
        z["P"] -= np.sum(ell*self.ops.dx(phi))/self.n
        z["joint"] = np.sum(ell-abs(y[0][1])**2-abs(y[1][1])**2)/self.n
        return z

    def rhs(self,y):
        u,v,f,pi,q,s,phi,ell = y
        g,k,omega,w,lam = self.args
        if self.fd:
            # Direct off-diagonal entries and explicit energy derivative.
            dx = selective_fd._dx
            U,V = abs(u)**2,abs(v)**2
            a = 1j*g*f**2*np.exp(1j*phi)
            du = -dx(u,self.n)+1j*(V.sum(axis=0)*u-v)
            dv = dx(v,self.n)+1j*(U.sum(axis=0)*v-u)
            du[0] += a.conj()*v[1]
            dv[0] -= a.conj()*u[1]
            du[1] += a*v[0]+1j*lam*(U[1]-V[1])*u[1]
            dv[1] -= a*u[0]+1j*lam*(U[1]-V[1])*v[1]
            R,dR = coupling(u,v,phi)
            dpi = selective_fd._dxx(f,self.n)-omega**2*f-k*q-2*g*f*R
            return du,dv,pi,dpi,s,-w**2*q-k*f,self.b*ell,-g*f*f*dR
        self.ops.orient = basis(phi)
        base = self.ops.rhs(y[:6],*self.args)
        # Component-two density exchange, without its transport divergence.
        z = 1j*np.exp(1j*phi)
        torque = 2*g*f*f*(z*(u[1].conj()*v[0]-v[1].conj()*u[0])).real
        return *base,self.b*ell,torque

    def step(self,y,dt):
        k1 = self.rhs(y)
        k2 = self.rhs(tuple(a+dt/2*d for a,d in zip(y,k1)))
        k3 = self.rhs(tuple(a+dt/2*d for a,d in zip(y,k2)))
        k4 = self.rhs(tuple(a+dt*d for a,d in zip(y,k3)))
        return tuple(a+dt/6*(r+2*s+2*t+w) for a,r,s,t,w in zip(y,k1,k2,k3,k4))


def coast(phi,ell,b,gap):
    return phi+gap*b*ell,ell.copy()


def shot(model,x,j,reference,phi0,sub):
    n = model.n
    dt,stride = 1/(sub*n),sub*n//8
    u0,v0,*aux = local.prepare(x,"p0")
    c = bridge.coeff(2*j)[:,None]
    y = (c*u0[:1],c*v0[:1],*aux,*reference)
    first = model.totals(y)
    centre = len(x)//2
    taps = [centre-3*n//2,centre+n]
    g,k,_,w,_ = model.args
    dx = model.ops.dx
    initial_osc = .5*(w*y[4][taps])**2
    phase = np.zeros_like(x)
    tracking,history,defects = [],[],[]
    for i in range(6*n*sub+1):
        u,v,f,pi,q,s,phi,ell = y
        R,dR = coupling(u,v,phi)
        fx = dx(f)
        force = -np.sum(2*g*f*fx*R+g*f*f*dR*dx(phi))/n
        rate = -model.b*g*np.sum(ell*f*f*dR)/n
        tracking.append([force,*(-k*s[taps]*f[taps]),4*g*f[centre]*fx[centre],rate])
        split = 2*g*f*f
        if i%stride == 0:
            z = model.totals(y)
            impulse,wa,wd,gradient,work = (local.simpson(np.asarray(tracking),dt)
                                           if i else np.zeros(5))
            spatial = dx((phase+split)*dt/3)[centre] if i else 0.
            osc = .5*(s[taps]**2+(w*q[taps])**2)-initial_osc
            tap = (u[:,centre]+v[:,centre]).sum()
            history.append([q[taps[1]],s[taps[1]],z["X"],np.max(abs(phi-phi0)),
                            z["rotor"],abs(tap),np.angle(tap)])
            defects.append([z[m]-first[m] for m in ("H","P","charge","joint")]+
                           [z["Pm"]-first["Pm"]-impulse,osc[0]-wa,osc[1]-wd,
                            spatial-gradient,z["rotor"]-first["rotor"]-work])
        phase += split*(1 if i==0 else (4 if i%2 else 2))
        if i<6*n*sub:
            y = model.step(y,dt)
    data = np.asarray(history)
    if not np.all(np.isfinite(data)) or not np.all(np.isfinite(defects)):
        raise ArithmeticError("nonfinite reading")
    keys = ("H","P","charge","joint","matter_impulse","actuator","detector","splitting","rotor_work")
    peaks = {}
    for key,col in zip(keys,np.array(defects).T):
        idx = int(abs(col).argmax())
        peaks[key] = [idx/8,float(col[idx])]
    early = float(abs(data[:9,:2]).max())
    blocked = [key for key,(_,v) in peaks.items() if abs(v)>=1e-6]
    if early>1e-8:
        blocked.append("early")
    dark = data[:,5].min()<.05 or abs(np.diff(np.unwrap(data[:,6]))).max()>=np.pi/2
    return dict(samples=data[:,:5].tolist(),first=first,last=z,peak=peaks,early=early,
                blocked=blocked,dark=bool(dark)),y[-2:]


def grid():
    # Keep the longest histories at the front of the study.
    for m in METHODS:
        for b in INVERSE:
            if b==256 or m!="time":
                for j in (4,12):
                    yield f"reuse_{b}_{j}_{m}"
    for m in aperture.METHODS:
        for j in (4,12):
            for a in OFFSETS[1:]:
                for sign in (-1,1):
                    yield f"angle_{a*sign}_{j}_{m}"
            yield f"angle_256_{j}_{m}"
            yield f"null_16_{j}_{m}"
        for j in (1,7,9,15):
            yield f"edge_0_{j}_{m}"
    for j in range(1,16):
        if j!=8:
            yield f"fixed_256_{j}_fine"


def trial(part):
    kind,param,j,method = part.split("_")
    j,param = int(j),int(param)
    scheme,n,sub,L = METHODS[method].split("_")
    n,sub,L = int(n),int(sub),int(L)
    x = np.arange(-L*n,L*n)/n
    b = param if kind in ("reuse","null") else (0 if kind=="fixed" else 1)
    phi0 = param*np.pi/256 if kind in ("angle","fixed") else 0.
    model = Model(n,len(x),b,0. if kind=="null" else 1/3,scheme=="fd")
    first,state = shot(model,x,j,(np.full_like(x,phi0),np.zeros_like(x)),phi0,sub)
    rows = {"first":first}
    if kind=="reuse":
        for gap in (0,24):
            start = coast(*state,b,gap)
            # Restore no rotor. Auxiliary matter and fields are fresh on each branch.
            drift = [float(abs(state[0]+t*b*state[1]/8).max()) for t in range(8*gap+1)]
            for same,idx in (("plus",j),("minus",16-j)):
                name = str(gap)+"_"+same
                try:
                    row,_ = shot(model,x,idx,start,phi0,sub)
                    row["coast"] = drift
                    row["external"] = {k:float(row["first"][k]-first["last"][k])
                                       for k in ("H","P","charge","joint","rotor")}
                    rows[name] = row
                except (ArithmeticError,ValueError) as err:
                    rows[name] = dict(lost=str(err))
    return dict(part=part,rows=rows,sources=sources())


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        from .rotor_score import reduce_trials
        reduce_trials()
