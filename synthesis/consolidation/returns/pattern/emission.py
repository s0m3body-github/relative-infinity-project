"""Two local output fields. Only receiver phases and local sample times enter blind()."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import motion as m

GRID = dict(law=m.D,angle=["0.60","0.85"],launch=["-0.4","0","0.4","push/0.4"],
            coupling=["0","0.001","0.004","0.016"],resolution=["16","32","64"])


def archive():
    return dict(motion=sha(Path(m.__file__)),emission=sha(Path(__file__)))


def fit(t,z):
    phase = -np.unwrap(np.angle(z))
    slope,offset = np.polyfit(t,phase,1)
    return dict(rate=float(slope),minimum=float(np.min(abs(z))),
                residual=float(np.max(abs(phase-slope*t-offset))))


def blind(t,right,left):
    r,l = fit(t,right),fit(t,left)
    a,b = r["rate"],l["rate"]
    if min(a,b,r["minimum"],l["minimum"])<1.e-9:
        return None
    return dict(right=r,left=l,velocity=(a-b)/(a+b),rate=2*a*b/(a+b),
                product=float(np.sqrt(a*b)),residual=max(r["residual"],l["residual"]))


def run(law,angle,launch,coupling,resolution):
    d,a,k,n = m.fraction(law),float(angle),float(coupling),int(resolution)
    mode,s = ("branch",launch) if "/" not in launch else launch.split("/")
    x = m.grid(n,198)
    z = m.prepare(x,a,float(s),d,mode)
    # Store w/k. At zero k evolve its linear response with the source undisturbed.
    y = np.zeros_like(z)
    step = m.stepper(n,d)
    c = np.cos(.5*k/n)
    b = -.5j/n*np.sinc(.5*k/n/np.pi)
    def mix(z,y):
        return c*z+k*k*b*y,c*y+b*z
    def account():
        record = m.observe(x,z,d)
        p = k*k*(y.conj()*m.derivative(y,1/n)).imag
        signal = float(k*k*np.vdot(y,y).real/n)
        interaction = 2*k*k*np.vdot(z,y).real/n
        return dict(energy=float(record["E"]+np.sum(p[0]-p[1])/n+interaction),
                    momentum=float(record["P"]+np.sum(p)/n),signal=signal,
                    norm=record["Q"]+signal,edge=record["edge"]+
                    float(k*k*np.sum(abs(y[:,abs(x)>195])**2)/n))
    initial = account()
    detectors = (84,92)
    trace = {D:[] for D in detectors}
    centre,phase = [],[]
    for tick in range(148*n+1):
        if tick%(n//2)==0:
            t = tick/n
            for D in detectors:
                if 22<=t-D<=56:
                    trace[D].append((y[0,len(x)//2+n*D],y[1,len(x)//2-n*D]))
            if 22<=t<=56:
                w = np.sum(abs(z)**2,axis=0)**2
                pos = float(np.dot(x,w)/np.sum(w))
                centre.append(pos)
                phase.append(np.sum(m.clock(x,z,pos)))
        if tick<148*n:
            z,y = mix(z,y)
            z = step(z)
            y = np.stack([np.roll(y[0],1),np.roll(y[1],-1)])
            z,y = mix(z,y)
    end = account()
    t = np.arange(22.,56.1,.5)
    near,far = (blind(t,*np.asarray(trace[D]).T) for D in detectors)
    return dict(parameters=dict(law=law,angle=angle,launch=launch,coupling=coupling,resolution=resolution),
        inputs=archive(),initial=initial,end=end,norm_error=abs(end["norm"]-initial["norm"]),
        energy_change=end["energy"]-initial["energy"],momentum_change=end["momentum"]-initial["momentum"],
        emitted=end["signal"],near=near,far=far,
        centre=dict(**fit(t,np.array(phase)),velocity=float(np.polyfit(t,centre,1)[0])))


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
