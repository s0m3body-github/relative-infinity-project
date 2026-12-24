"""Cross temporal weights with free and opposite frequencies on one saved signal."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import receivers as m

GRID = dict(law=["1","0","0.5","linear"],resolution=["16","32","64"])


def archive():
    return dict(estimator=sha(Path(__file__)),baseline=m.archive())


def fit(y,t,r,initial,power,locked):
    # The window is a weight on squared errors. Squaring Hann instead applies
    # the taper directly to the residual before taking the squared norm.
    weight = np.maximum(0.,np.hanning(len(t)))**power
    scale = np.sqrt(weight[:,None])
    time = t-t.mean()
    def solve(x):
        rates = [x[0],-x[0] if locked else x[1]]
        basis = np.exp(-1j*np.outer(time,rates))
        a,b = np.linalg.lstsq(scale*basis,scale*y,rcond=None)[0]
        return a,b,basis@np.array([a,b])-y,rates
    def objective(x):
        err = solve(x)[2]*scale
        return np.r_[err.real.ravel(),err.imag.ravel()]
    seed = [initial["positive"]] if locked else [initial["positive"],initial["negative"]]
    result = least_squares(objective,seed,jac="3-point",ftol=1.e-12,gtol=1.e-12,xtol=1.e-12,
        bounds=([.7],[1.12]) if locked else ([.7,-1.12],[1.12,-.7]),max_nfev=60)
    a,b,err,rates = solve(result.x)
    norm = np.linalg.norm
    pred = r*m.partner(a)
    middle = abs(time)<=100
    def rms(mask):
        return float(norm(err[mask])/max(norm(y[mask]),1.e-30))
    return dict(positive=float(rates[0]),negative=float(rates[1]),ok=bool(result.success),
        mismatch=float(norm(b-pred)/max(norm(b),1.e-30)),
        ratio=float(norm(b)/max(norm(a),1.e-30)),weighted=float(norm(scale*err)/max(norm(scale*y),1.e-30)),
        middle=rms(middle),edges=rms(~middle),full=rms(slice(None)))


def analyze(y,r):
    windows = []
    for i in (0,400,800):
        data = y[i:i+401]
        t = np.arange(400+i,801+i)
        baseline = m.tones(data,t,r)
        pairs = {tag:{mode:fit(data,t,r,baseline,k,mode=="opposite") for mode in ("free","opposite")}
                 for k,tag in enumerate(("uniform","hann","hann_squared"))}
        windows.append(dict(baseline=baseline,**pairs))
    return windows


def run(law,resolution):
    n = int(resolution)
    x = m.o.g.m.grid(n,1640)
    z = m.o.start(x,n,12,16)
    def totals():
        return {k:float(np.sum(v)/n) for k,v in m.o.fields(z,n,law).items() if k!="K"}
    first = totals()
    m.o.advance(z,n,law,400*n,16*n+1)
    result,signals = {},{}
    for sign,side in ((1,"right"),(-1,"left")):
        v = sign*.107214
        mask = abs(x-400*v)<12.
        c = float(x[mask][np.argmax(np.sum(abs(z[:,mask])**2,axis=0))])
        area = z[:,abs(x-c)<=20]
        q = float(np.sum(abs(area)**2)/n)
        d = m.pairing.charge(area,n)
        _,r = m.pairing.separate(q,d)
        result[side] = dict(c=c,v=v,Q=q,D=m.pairing.realpair(d),ratio=m.pairing.realpair(r))
        signals[side] = []
    offsets = np.arange(-4.,5.)
    for t in range(400,1601):
        if t>400:
            m.o.advance(z,n,law,n,(t-1+16)*n+1)
        for side,a in result.items():
            centre = a["c"]+a["v"]*(t-400)
            signals[side].append(m.array(z,n,centre+offsets))
    for side,a in result.items():
        data = np.array(signals[side])
        a["windows"] = analyze(data,complex(*a["ratio"]))
    # Retain exact complex samples so a change of window never requires a third propagation.
    evidence("signals",{side:np.asarray(v,dtype=np.complex128).view(np.float64).tolist()
                        for side,v in signals.items()})
    return dict(parameters=dict(law=law,resolution=resolution),inputs=archive(),
                first=first,last=totals(),sides=result)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
