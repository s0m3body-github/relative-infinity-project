"""Causal launch of the two chiral log-mass channels on the even half ring."""
import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline
from rip_queue.data import sha
from . import scheduled, joint_history as j, null_clocks as old, moment_response as m, carrier as c

K = np.pi/32


def bump(x):
    r = x/32
    z = np.zeros_like(r)
    ok = (r>0)&(r<1)
    z[ok] = np.exp(4-1/(r[ok]*(1-r[ok])))
    return z


def packet(x,angles,d,A):
    level = A*bump(x-d)
    U = CubicSpline(x,np.expm1(level)).antiderivative()
    lag = (U(x)-U(0.))/2
    factors = np.stack((np.ones_like(x),np.exp(level/2)))
    return np.stack([c.profile(x+lag,a,1.,1.)*np.exp(-1j*np.cos(a)*lag)*factors for a in angles])


@njit
def pass_wave(z,F,n,steps,ramp):
    end = z.shape[2]-1
    N = 2*end
    tmp = np.empty_like(z)
    current = np.zeros(end+1)
    nxt = np.empty_like(current)
    taps = np.empty((1+steps//(n//4),2),np.complex128)
    for it in range(steps+1):
        a = 1.
        if it<ramp:
            r = it/ramp
            a = r**3*(10+r*(-15+6*r))
        for i in range(end+1):
            nxt[i] = np.expm1(.5*a*(F[(it+i)%N]+F[(it-i)%N]))
        if it:
            j.advance(z,current,nxt,n,1,0,tmp)
        current,nxt = nxt,current
        if it%(n//4)==0:
            for i in range(2):
                taps[it//(n//4),i] = z[i,0,0]+z[i,1,0]
    return taps


def trial(key,amp=.2):
    pair,mode,d,n = key.split("_")
    d,n = int(d),int(n)
    angles = m.PAIRS[pair]
    x = np.arange(128*n+1)/n
    p = np.arange(256*n)/n
    plain = np.stack([c.profile(x,a,1.,1.) for a in angles])
    incoming = mode in ("plain","exact","silent")
    if mode=="silent":
        amp = 0.
    if incoming:
        F = amp*bump(p-d)
        ideal = packet(x,angles,d,amp)
    else:
        F = amp*np.cos(K*(p-d))
        ideal = old.transformed(x,angles,-d,amp,K)
    z = ideal.copy() if mode in ("exact","crest") else plain.copy()
    z[:,:,-1] = z[:,:,-1].real
    def rho(v):
        a = np.sum(abs(v)**2,axis=1)
        return (2*a.sum(axis=1)-a[:,0]-a[:,-1])/n
    q0 = rho(z)
    missing = float(np.sqrt(max(rho(ideal-plain)/rho(plain))))
    tail = float(np.sqrt(max(rho(plain*(x>d))/rho(plain))))
    taps = pass_wave(z,F,n,(d+64)*n,d*n if mode=="ramp" else 0)
    phi = j.h.q.phase_trace(taps)/np.cos(angles)[:,None]
    rate = np.diff(phi[:,4*d:],axis=1)*4
    gap = rate[1]-rate[0]
    return dict(rate=float(max(abs(gap))),signed=gap.tolist(),phase=float(gap.sum()/4),
        modulation=float(max(abs(rate[0]-1))),preparation=missing,tail=tail,
        minimum=float(np.min(abs(taps))),charge=float(max(abs(q0-rho(z)))),
        initial=float(max(abs(q0-4*np.array(angles)))))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,n = key.rsplit("_",1)
        if v["charge"]>1.e-9 or v["initial"]>1.e-7 or v["minimum"]<1.e-5:
            flags.append(key+" clock")
        out.setdefault(tag,{})[n] = {k:v[k] for k in ("rate","phase","modulation","preparation","tail")}
    for tag,group in out.items():
        meshes = sorted(map(int,group))
        estimates = []
        for n in meshes:
            if n//2 not in meshes:
                continue
            def history(mesh):
                return np.array(rows[f"{tag}_{mesh}"]["signed"])
            value = (4*history(n)-history(n//2))/3
            estimates.append(value)
            group[str(n)]["estimated"] = float(max(abs(value)))
        if len(estimates)>1:
            group["change"] = float(max(abs(estimates[-1]-estimates[-2])))
        if "_plain_" in tag:
            other = tag.replace("_plain_","_exact_")
            group["tail_effect"] = {str(n):float(max(abs(np.array(rows[f"{tag}_{n}"]["signed"])-
                rows[f"{other}_{n}"]["signed"]))) for n in meshes if "signed" in rows.get(f"{other}_{n}",{})}
    return dict(groups=out)


if __name__=="__main__":
    scheduled.study("incoming-clock","incoming_clock",{**j.h.q.SOURCES,
        **{k:sha(scheduled.AREA/k) for k in ("extended_forecast.md","moment_response.py",
                  "joint_history.py","slow_history.py","null_clocks.py")}},trial,reduce)
