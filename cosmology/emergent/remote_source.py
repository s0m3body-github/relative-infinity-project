"""Fixed-charge response to an infinitesimal external scalar source on the seam."""
from . import scheduled, common_probe as b, probe_range as p
from rip_queue.data import sha
from scipy.special import lambertw
import numpy as np


def limit(typ,load,length):
    C = b.d.MU*length/2
    h = -float(lambertw(2*load*np.sum(np.sin(b.TYPES[typ]))/np.tanh(C)).real)
    return dict(centre=h,rate=1/(1-h),mechanical=1/(1-h*.5*(1-2*C/np.sinh(2*C))))


def trial(key):
    typ,strength,scale,length,n = key.split("_")
    load,s,L,n = b.LOADS[strength],int(scale),int(length),int(n)
    alpha = b.d.MU*load/s
    angles = np.array(b.TYPES[typ])
    def kernel(s,n,L):
        with np.errstate(over="ignore",invalid="ignore"):
            return p.integrated(s,n,L)
    j,y,h,J,S,err = b.d.profile(angles,s,alpha,0.,n,L,kernel)
    A,B,w = j.split(y)
    W = 2*j.W
    mu,C = j.mu,j.mu*j.H
    shape = np.cosh(mu*j.x)
    charge = float(W@(shape*S))
    tail = -2*np.sinh(C)*h[-1]/load
    dy = b.d.linear(J,np.r_[np.zeros(len(y)),shape])
    a,beta,dw = j.split(dy[:len(y)])
    dh = dy[len(y):]
    z = A*A+B*B
    dz = 2*(A*a+B*beta)
    dS = S*dh+4*np.exp(h)*np.sum(A*a-B*beta,axis=0)
    hp = alpha*(j.DG@S)
    dhp = mu*np.sinh(mu*j.x)+alpha*(j.DG@dS)
    # Derivative of the on-shell matter and field energies, excluding the source.
    de = 4*((dz@j.W)@w+(z@j.W)@dw)+2*W@np.sum(z*dz,axis=0)
    de += W@(hp*dhp+mu**2*h*dh)/alpha
    E = 4*(z@j.W)@w+W@(z*z).sum(axis=0)+W@(hp**2+mu**2*h*h)/(2*alpha)
    edge = 2*j.H*(2*(w-np.exp(h[-1]))@A[:,-1]**2+np.sum(A[:,-1]**4)-.5*(mu*h[-1])**2/alpha)
    ax = -B*(np.exp(h)+w[:,None]+z)
    bx = -A*(np.exp(h)-w[:,None]-z)
    M = 2*W@(w@z+np.sum(A*bx-B*ax,axis=0))+W@(hp**2)/alpha
    common = (W@S+mu**2*(W@(h*h))/alpha)/M
    rates = dw/w
    model = limit(typ,load,L)
    return dict(charge=charge,tail=float(tail),energy_check=float(de+tail-charge),
                E=float(E),M=float(M),pressure=float(M-E-edge),B=float(edge),
                common=float(common),mechanical=float(charge/M),rate=rates.tolist(),
                centre=float(h[0]),prediction=model,ratio_error=float(charge/M-model["mechanical"]),
                rate_error=float(max(abs(rates-model["rate"]))),
                difference=float(rates[-1]-rates[0]),q_error=float(4*max(abs(z@j.W-angles))),
                dq=float(4*max(abs(dz@j.W))),error=err)


def reduce(rows,flags):
    out = {}
    checks = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,n = key.rsplit("_",1)
        out.setdefault(tag,{})[n] = v
        for field in ("energy_check","pressure","q_error","dq","error","tail_error"):
            value = abs(v[field]) if field!="tail_error" else abs(v["tail"]-v["charge"])
            checks[field] = max(checks.get(field,0.),value)
            if value>1.e-6:
                flags.append(key+" "+field)
    combined = {}
    for tag,q in out.items():
        if len(q)!=2:
            flags.append(tag+" incomplete")
            continue
        a,c = q["176"],q["240"]
        combined[tag] = dict(**c,mesh=abs(c["mechanical"]-a["mechanical"]),
                            rate_mesh=float(max(abs(np.subtract(c["rate"],a["rate"])))))
    return dict(series=combined,checks=checks)


if __name__=="__main__":
    scheduled.study("remote-source","remote_source",{k:sha(scheduled.AREA/k) for k in (
        "log_dressing.py","common_probe.py","probe_range.py","cancellation.py")},trial,reduce)
