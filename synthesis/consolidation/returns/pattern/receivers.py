"""Profile-independent temporal comparison on the previously reported trajectories."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import pairing, outgoing as o

GRID = dict(phase=["16","0"],law=["1","0","linear"],resolution=["16","32","64"])


def archive():
    return dict(code=sha(Path(__file__)),field=pairing.archive())


def partner(v):
    u,w = v.reshape(2,-1)
    return np.r_[u.conj(),-w.conj()]


def array(z,n,xx):
    # Cubic interpolation. Both components use the same event locations.
    f = n*xx+z.shape[1]//2
    i = np.floor(f).astype(int)
    if i.min()<1 or i.max()+2>=z.shape[1]:
        raise ArithmeticError("receiver outside array")
    f -= i
    return (z[:,i-1]*(-f*(f-1)*(f-2)/6)+z[:,i]*((f+1)*(f-1)*(f-2)/2)
            -z[:,i+1]*((f+1)*f*(f-2)/2)+z[:,i+2]*((f+1)*f*(f-1)/6)).reshape(-1)


def rate(y,t,sign):
    # Maximize the joint complex power over a signed band and refine its largest peak.
    length = 8192
    w = -2*np.pi*np.fft.fftfreq(length)
    power = np.sum(abs(np.fft.fft(y,length,axis=0))**2,axis=1)
    j = np.argmax(np.where((w*sign>.7)&(w*sign<1.12),power,-1.))
    def goal(a):
        u = np.exp(1j*a*t)@y
        return -float(np.vdot(u,u).real)
    return float(minimize_scalar(goal,bounds=(w[j]-.001,w[j]+.001),
                 method="bounded",options={"xatol":1.e-12}).x)


def tones(y,t,ratio):
    plus = rate(y,t,1)
    def basis(w):
        return np.exp(-1j*w*t)[:,None]
    def solve(x,z):
        mat = np.hstack((basis(x),basis(z)))
        a,b = np.linalg.lstsq(mat,y,rcond=None)[0]
        return a,b
    b = 0.
    minus = -plus
    for _ in range(3):
        primary = y-basis(minus)*b
        plus = rate(primary,t,1)
        a = (basis(plus).conj().T@primary)[0]/len(t)
        minus = rate(y-basis(plus)*a,t,-1)
        a,b = solve(plus,minus)
    # Anchor both signed phases at the midpoint for comparing their complex amplitudes.
    a,b = (u*np.exp(-1j*w*t.mean()) for u,w in ((a,plus),(b,minus)))
    fitted = basis(plus)*np.exp(1j*plus*t.mean())*a+basis(minus)*np.exp(1j*minus*t.mean())*b
    pred = ratio*partner(a)
    norm = np.linalg.norm
    return dict(positive=plus,negative=minus,sum_rate=plus+minus,
        ratio=float(norm(b)/max(norm(a),1.e-30)),
        locked_error=float(norm(b-pred)/max(norm(b),1.e-30)),
        secondary_relative_to_primary=float(norm(b-pred)/max(norm(a),1.e-30)),
        fit_error=float(norm(fitted-y)/max(norm(y),1.e-30)),
        intensity=float(np.mean(np.sum(abs(y)**2,axis=1))))


def run(phase,law,resolution):
    n = int(resolution)
    x = o.g.m.grid(n,1640)
    z = o.start(x,n,12,int(phase))
    def integrals():
        f = o.fields(z,n,law)
        return {k:float(np.sum(f[k])/n) for k in ("Q","E","P")}
    initial = integrals()
    o.advance(z,n,law,400*n,16*n+1)
    velocity = .34144 if phase=="0" else .107214
    offsets = np.linspace(-24,24,13) if phase=="0" else np.linspace(-4,4,9)
    sides,signals = {},{}
    for sign,tag in ((1,"right"),(-1,"left")):
        pos = sign*velocity*400
        if phase=="16":
            allowed = abs(x-pos)<12.
            pos = float(x[allowed][np.argmax(np.sum(abs(z[:,allowed])**2,axis=0))])
        mask = abs(x-pos)<=20
        q = float(np.sum(abs(z[:,mask])**2)/n)
        d = pairing.charge(z[:,mask],n)
        base,r = pairing.separate(q,d)
        sides[tag] = dict(start=pos,velocity=sign*velocity,charge=pairing.realpair(d),
                         Q=q,base=float(base),r=pairing.realpair(r),predicted_ratio=float(abs(r)))
        signals[tag] = []
    for t in range(400,1601):
        if t>400:
            o.advance(z,n,law,n,(t-1+16)*n+1)
        for tag,v in sides.items():
            pos = v["start"]+v["velocity"]*(t-400)
            signals[tag].append(array(z,n,pos+offsets))
    for tag,v in sides.items():
        y = np.array(signals[tag])
        centre = y[:,[len(offsets)//2,len(offsets)+len(offsets)//2]]
        for k,f in (("array",y),("centre",centre)):
            v[k] = [tones(f[i:i+401],np.arange(400+i,801+i),complex(*v["r"]))
                    for i in (0,400,800)]
    return dict(parameters=dict(phase=phase,law=law,resolution=resolution),inputs=archive(),
                initial=initial,final=integrals(),offsets=offsets.tolist(),sides=sides)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
