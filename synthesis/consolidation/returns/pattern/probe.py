"""A distinguishable right-moving signal with reciprocal phase coupling to the same currents."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import motion as m

GRID = dict(law=m.D,angle=["0.60","0.85"],speed=["-0.4","0","0.4"],
            amount=["0","0.04","0.4"],resolution=["20","40","80"])


def archive():
    return dict(motion=sha(Path(m.__file__)),probe=sha(Path(__file__)))


def run(law,angle,speed,amount,resolution):
    n,d,a,s,q = int(resolution),m.fraction(law),float(angle),float(speed),float(amount)
    T = 80
    x = m.grid(n,118)
    z = m.profile(x,a,s,d)
    y = np.exp(-.125*(x+20)**2+1.5j*x)
    y /= np.linalg.norm(y)/np.sqrt(n)
    free = np.roll(y,T*n)
    step = m.stepper(n,d)
    fractions = np.array([d,1-d])[:,None]
    def account():
        record = m.observe(x,z,d)
        p = float(q*np.sum((y.conj()*m.derivative(y,1/n)).imag)/n)
        interaction = -float(q*np.sum(abs(y)**2*fractions*abs(z)**2)/n)
        return dict(signal=p,P=p+record["P"],E=p+record["E"]+interaction,link=interaction,
                    Q=record["Q"],probe_norm=float(np.sum(abs(y)**2)/n))
    def half(z,y):
        density = np.sum(fractions*abs(z)**2,axis=0)
        return (z*np.exp(.5j*q*fractions*abs(y)**2/n) if q else z),y*np.exp(.5j*density/n)
    initial = account()
    for _ in range(T*n):
        z,y = half(z,y)
        z,y = step(z),np.roll(y,1)
        z,y = half(z,y)
    end = account()
    g = np.hypot(1.,s)
    v = s/g
    predicted = 2*a*(1+(2*d-1)*v)/(1-v)
    phase = np.vdot(free,y)/n
    reference = m.profile(x-v*T,a,s,d)*np.exp(-1j*np.cos(a*(1+2*d*s*s))*T/g)
    overlap = np.vdot(reference,z)/(4*a*n)
    return dict(parameters=dict(law=law,angle=angle,speed=speed,amount=amount,resolution=resolution),
        inputs=archive(),initial=initial,end=end,P_error=end["P"]-initial["P"],E_error=end["E"]-initial["E"],
        delay=float(np.sum(x*(abs(free)**2-abs(y)**2))/n),
        phase=float(np.angle(phase)),prediction=float(predicted),
        phase_error=float(np.angle(phase*np.exp(-1j*predicted))),
        change=float(np.angle(overlap)),contrast=float(abs(phase)),shape=float(abs(overlap)))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
