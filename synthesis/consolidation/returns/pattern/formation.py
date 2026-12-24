"""Do unshaped waves leave a stationary recurrence after dispersive waves exit?"""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import motion as m

PREPS = ["smooth","odd","towards","away"]
GRID = dict(model=["linear/2.4"]+[d+"/"+q for d in m.D for q in ("0.9","2.4","3.4")],
            preparation=PREPS,width=["1.4","2.8"],resolution=["16","32","64"])


def archive():
    return dict(motion=sha(Path(m.__file__)),formation=sha(Path(__file__)))


def launch(x,prep,q,width,n):
    if prep in ("smooth","odd"):
        a = np.exp(-.5*(x/width)**2)
        z = np.array([a,a if prep=="smooth" else -a],complex)
    else:
        # Positive free branch at one carrier wave number. No localized solution used.
        k = .8 if prep=="towards" else -.8
        g = np.hypot(1.,k)
        a = np.exp(-.5*((x+10)/width)**2+1j*k*(x+10))
        z = np.sqrt([g+k,g-k])[:,None]*a
        z += z[::-1,::-1].copy()
    return z*np.sqrt(q*n)/np.linalg.norm(z)


def core(x,z,n):
    # Half weight at the two ends of the interval. Use Q alone to infer a.
    cut = abs(x)<=12
    t = x[cut]
    u,v = z[:,cut]
    rho = abs(u)**2+abs(v)**2
    amount = float((sum(rho)-.5*(rho[0]+rho[-1]))/n)
    conv = 2*np.imag(u.conj()*v)
    diff = m.derivative(abs(z[0])**2,1/n)[cut]-conv
    out = dict(inside=amount,conversion_error=float(np.max(abs(diff))),
               left=float(sum(conv[t<0])/n),right=float(sum(conv[t>0])/n),
               a=None,shape=None,rate=None)
    def gap(a):
        return 8*np.arctan(np.tan(a/2)*np.tanh(12*np.sin(a)))-amount
    if 1.e-10<amount and gap(1.5)>0:
        a = brentq(gap,0,1.5)
        reference = m.profile(t,a,0.,0.)
        out.update(a=a,rate=float(np.cos(a)),shape=m.overlap(reference,z[:,cut]))
    return out


def run(model,preparation,width,resolution):
    d0,q = model.split("/")
    d,n,q = (0. if d0=="linear" else m.fraction(d0)),int(resolution),float(q)
    strength = float(d0!="linear")
    x = m.grid(n,240)
    z = launch(x,preparation,q,float(width),n)
    initial = m.observe(x,z,d,strength=strength)
    step = m.stepper(n,d,strength=strength)
    def window(lo,hi):
        phase,core_amount,peak = [],[],[]
        for tick in range((hi-lo)*n+1):
            if tick%(n//2)==0:
                u,v = z[:,len(x)//2]
                phase.append(u)
                peak.append(abs(u)**2+abs(v)**2)
                core_amount.append(float(np.sum(abs(z[:,abs(x)<=12])**2)/n))
            if tick<(hi-lo)*n:
                z[:] = step(z)
        t = np.arange(lo,hi+.1,.5)
        angle = -np.unwrap(np.angle(phase))
        rate,base = np.polyfit(t,angle,1)
        last = core(x,z,n)
        pred = last["rate"]
        return dict(**last,observed=float(rate),residual=float(np.max(abs(angle-rate*t-base))),
            rate_difference=None if pred is None else float(rate-pred),
            fraction=last["inside"]/q,variation=float(np.ptp(core_amount)/q),
            centre_min=float(min(peak)),centre_max=float(max(peak)))
    for _ in range(64*n):
        z = step(z)
    early = window(64,112)
    for _ in range(32*n):
        z = step(z)
    late = window(144,192)
    end = m.observe(x,z,d,strength=strength)
    return dict(parameters=dict(model=model,preparation=preparation,width=width,resolution=resolution),
        inputs=archive(),initial=initial,end=end,early=early,late=late,
        energy_change=end["E"]-initial["E"],momentum_change=end["P"]-initial["P"],
        norm_error=abs(end["Q"]-q))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
