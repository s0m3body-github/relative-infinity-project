"""Drive-order test with paired numerical errors and independent coefficient transport."""
import sys
import numpy as np
from rip_queue.data import sha
from . import rotor, bridge, local, aperture, weak_series

FILES = ("weak.py","weak_score.py","weak_series.py","weak-forecast.md","public_weak_push.json",
         "test_weak.py","orthogonal_results.json")
ANGLES = {"zero":0.,"plus":1e-5,"minus":-1e-5,"halfplus":.5e-5,"halfminus":-.5e-5}


def sources():
    return {**rotor.sources(),**{k:sha(local.AREA/k) for k in FILES}}


class Current(rotor.Model):
    def __init__(self,n,size,b,law,g,fd):
        super().__init__(n,size,b,1/3 if law in ("both","second") else 0.,fd)
        self.args = (g,*self.args[1:])
        self.left = 1/3 if law in ("both","first") else 0.

    def rhs(self,y):
        rates = super().rhs(y)
        if self.left:
            u,v = y[:2]
            shift = 1j*self.left*(abs(u[0])**2-abs(v[0])**2)
            rates[0][0] += shift*u[0]
            rates[1][0] -= shift*v[0]
        return rates

    def totals(self,y):
        z = super().totals(y)
        if self.left:
            J = abs(y[0][0])**2-abs(y[1][0])**2
            change = self.left*np.sum(J**2)/(2*self.n)
            z["bare"] -= change
            z["H"] -= change
        return z


# Keep the registered detector and ledger, changing the incident peak only.
def shot(model,x,j,reference,phi0,sub,peak):
    n = model.n
    dt,stride = 1/(sub*n),sub*n//8
    u0,v0,*aux = local.prepare(x,"p0")
    aux[2] *= peak/3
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
        R,dR = rotor.coupling(u,v,phi)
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
    for b in (0,1):
        for n in (128,64):
            yield f"series_{b}_{n}"
    for method in rotor.METHODS:
        for b in (0,1):
            for a in (8,4,2,1):   # unit 3/16
                yield f"{b}_{a}_2_second_zero_{method}"
            for a in (4,2):
                yield f"{b}_{a}_1_second_zero_{method}"
            for a in (8,2):
                for law in ("first","both"):
                    yield f"{b}_{a}_2_{law}_zero_{method}"
        for a in (4,2):
            for angle in list(ANGLES)[1:]:
                yield f"1_{a}_2_second_{angle}_{method}"


def trial(part):
    if part.startswith("series_"):
        _,b,n = part.split("_")
        return dict(series=weak_series.evolve(int(n),int(b)),sources=sources(),part=part)
    b,a,g,law,angle,method = part.split("_")
    code,n,sub,L = rotor.METHODS[method].split("_")
    n,sub,L = int(n),int(sub),int(L)
    x = np.arange(-L*n,L*n)/n
    m = Current(n,len(x),int(b),law,int(g)/4,code=="fd")
    phi = np.pi/2+ANGLES[angle]
    traces = [shot(m,x,j,(np.full_like(x,phi),np.zeros_like(x)),phi,sub,int(a)*3/16)[0]
              for j in (4,12)]
    return dict(sources=sources(),part=part,rows=traces,
                invalid=any(z["blocked"] for z in traces),tap=any(z["dark"] for z in traces))


def interval(x,y):
    if y[0]<=y[1]:
        return None
    return [max(0.,x[0]-x[1])/(y[0]+y[1]),(x[0]+x[1])/(y[0]-y[1])]


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        from .weak_score import reduce_trials
        reduce_trials()
