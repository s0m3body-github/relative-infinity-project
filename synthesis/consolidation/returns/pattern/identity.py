"""An equal-energy family of Gaussians observed during formation and after settling."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import emission as e, formation as f, motion as m

Q = 2.4
WIDTHS = ["equal1.4","equal2.8","plain2.8","equal1.6","equal1.8","equal2.0",
          "equal2.2","equal2.4","equal2.6","equal3.2","equal3.6","plain3.6"]
SHAPES = [d+"/"+w for d in m.D for w in WIDTHS]+["linear/"+w for w in WIDTHS[:3]]
GRID = dict(shape=SHAPES,coupling=["0","0.001","0.016"],resolution=["16","32","64"])


def archive():
    return dict(identity=sha(Path(__file__)),motion=sha(Path(m.__file__)),
                emission=sha(Path(e.__file__)),formation=sha(Path(f.__file__)))


def energy(width,k):
    return float(Q*(k+np.exp(-(k*width)**2))-Q*Q/(4*np.sqrt(2*np.pi)*width))


def prepare(x,n,tag):
    w = float(tag[5:])
    k = 0.
    if tag.startswith("equal") and w!=1.4:
        k = brentq(lambda p:energy(w,p)-energy(1.4,0.),-1.,0.,xtol=1.e-15)
    z = f.launch(x,"smooth",Q,w,n)
    return z*np.exp(1j*k*x*np.array([[1.],[-1.]])),k


def run(shape,coupling,resolution):
    law,prep = shape.split("/")
    n,b = int(resolution),float(coupling)
    x = m.grid(n,450)
    z,k = prepare(x,n,prep)
    strength = float(law!="linear")
    d = m.fraction(law) if strength else 0.
    step = m.stepper(n,d,strength=strength)
    y = np.zeros_like(z)
    c = np.cos(.5*b/n)
    u = -.5j/n*np.sinc(.5*b/n/np.pi)
    def mix(z,y):
        if b==0.:
            return z,y+u*z
        return c*z+b*b*u*y,c*y+u*z
    def account():
        record = m.observe(x,z,d,strength=strength)
        p = b*b*(y.conj()*m.derivative(y,1/n)).imag
        signal = float(b*b*np.vdot(y,y).real/n)
        interaction = 2*b*b*np.vdot(z,y).real/n
        return dict(energy=float(record["E"]+np.sum(p[0]-p[1])/n+interaction),
                    momentum=float(record["P"]+np.sum(p)/n),signal=signal,
                    norm=record["Q"]+signal,edge=record["edge"]+
                    float(b*b*np.sum(abs(y[:,abs(x)>447])**2)/n))
    def inventory():
        fields = m.fields(z,1/n,d,strength=strength)
        def inside(q,L):
            g = fields[q][abs(x)<=L]
            return float((np.sum(g)-.5*(g[0]+g[-1]))/n)
        return dict(core=f.core(x,z,n),energy12=inside("E",12),energy24=inside("E",24),
                    norm24=inside("Q",24),total=account())
    initial = account()
    records = {}
    centre = len(x)//2
    ends = (192,336)
    trace = {end:{D:[] for D in (0,48,64)} for end in ends}
    for tick in range(400*n+1):
        if tick%(n//2)==0:
            t = tick/n
            for end in ends:
                if t==end:
                    records[end] = inventory()
                if end-48<=t<=end:
                    trace[end][0].append(z[0,centre])
                for D in (48,64):
                    if end-48<=t-D<=end:
                        trace[end][D].append((y[0,centre+n*D],y[1,centre-n*D]))
        if tick<400*n:
            z,y = mix(z,y)
            z = step(z)
            y = np.stack([np.roll(y[0],1),np.roll(y[1],-1)])
            z,y = mix(z,y)
    final = account()
    for end in ends:
        t = np.arange(end-48,end+.1,.5)
        records[end].update(local=e.fit(t,np.array(trace[end][0])),
            near=e.blind(t,*np.asarray(trace[end][48]).T),far=e.blind(t,*np.asarray(trace[end][64]).T))
    return dict(parameters=dict(shape=shape,coupling=coupling,resolution=resolution),inputs=archive(),
        gradient=k,initial=initial,final=final,first=records[192],late=records[336],
        emitted=final["signal"],edge=final["edge"],norm_error=abs(final["norm"]-Q),
        energy_change=final["energy"]-initial["energy"],momentum_change=final["momentum"]-initial["momentum"])


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
