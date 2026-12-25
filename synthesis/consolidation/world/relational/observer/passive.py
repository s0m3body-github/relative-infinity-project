"""Impulse, cost and microwave controls. No fitted input or wave trajectory."""
from math import cos, exp, log, pi, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad, solve_ivp

from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/s for s in ("protocol.md","protocol-push.json","correction-push.json","microwave-protocol.md","test_passive.py",
                          "../reflector/mirror-hoi.json")]
PERIOD = 384.
D = 48.
K = .01
W = 2*pi/PERIOD
ETA = log(1+2*K)
DELAYS = (64,96,128,192,288,384)
PARTS = (*("d"+str(d) for d in DELAYS), "split","cost","tests","estimator",
         *("records"+str(i) for i in range(8)))


def split(k,m):
    a = k/(1+sqrt(1+2*k/m))
    return a,k-a


def cost(k,delta,m):
    return delta/k*(1+delta/(2*m))


def returned(k,delta,w):
    return .5*(1-(1+delta)**2/(1+2*k-2*w))


def profile(t):
    return ETA/(2*D)*(1-4*cos(2*pi*t/D)/3+cos(4*pi*t/D)/3) if 0<t<D else 0.


def benchmark(d,wait,n):
    def integrate(pulses):
        def rhs(t,y):
            force = sum(amp*profile(t-start) for start,amp in pulses)
            return (y[1],-W**2*y[0]-force,force)
        x,v,eta = solve_ivp(rhs,(0.,1152.),(0.,0.,0.),method="DOP853",
                        rtol=2.e-12,atol=1.e-14,max_step=D/n).y[:,-1]
        return complex(v,W*x),float(eta)
    first,eta = integrate([(wait,2.)])
    pair,eta2 = integrate([(wait,1.),(wait+d,1.)])
    empty,_ = integrate([])
    # Compare to direct integration against the Green function.
    def transform(offset):
        real,imag = [quad(lambda t:fun(W*(1152-offset-t))*profile(t),0,D,
                          epsabs=1.e-14)[0] for fun in (np.cos,np.sin)]
        return -complex(real,imag)
    ref = transform(wait)
    shifted = transform(wait+d)
    ratio = abs(pair/first)**2
    expected = cos(W*d/2)**2
    return dict(wait=wait,steps_per_lobe=n,first=[first.real,first.imag],
                second=[pair.real,pair.imag],ratio=ratio,expected=expected,
                state_gap=abs((pair-first)/first),state_ratio=abs(pair/first),
                energy_a=.5*abs(first)**2,energy_b=.5*abs(pair)**2,
                worst=max(abs(empty),abs(ratio-expected),abs(eta/ETA-1),abs(eta2/ETA-1),
                          abs((2*ref-first)/first),abs((ref+shifted-pair)/first)))


def bound(p):
    if not 0<=p<=1:
        raise ValueError("invalid central weight")
    return min(1.,2*p)


def estimator():
    raw = json.loads((HERE.parent/"reflector/mirror-hoi.json").read_bytes())
    point = raw["results"]["correlations"]["rows"][0]
    if point["channel"]!="reflected":
        raise ValueError("wrong channel")
    errors = []
    for z in (0.,2.):
        x = point["observed"]+z*point["error"]
        errors.append(dict(errors=z,target=x,centre_weight_max=x/2,
            min_negative_covariance=2/3-x,min_difference_rms=2*sqrt(2/3-x),
            max_denominator_factor=1/(3*(1-x)),equal_mean_factor=sqrt(1/(3*(1-x)))))
    return dict(margins=errors,observed=point["observed"],error=point["error"],flags=[])


def records(seed):
    rng = np.random.default_rng(20261225+seed)
    data,flags = [],[]
    for n in (256,4096):
        alternating = np.tile([0.,2.],n//2)
        block = np.repeat([0.,2.],n//2)
        sources = [alternating, np.ones(n),block]
        for j in range(24):
            x = rng.lognormal(0.,1.,n)
            x = np.tanh(x+.8*np.roll(x,1)-.5*np.roll(x,3))**2
            sources.append(x/np.mean(x))
        def value(x,y,p):
            return float(np.mean(x*(p*y+.5*(1-p)*(np.roll(y,1)+np.roll(y,-1)))))
        checks = []
        for p in (0.,.25,.255,.305,1/3,.5,.75,1.):
            theoretical = bound(p)
            lowest = min(value(a,a,p) for a in sources)
            deltas = []
            for x in sources:
                for y in (np.roll(x,1),2-block,sources[-1]):
                    err = np.mean(((x-y)/2)**2)
                    deltas.append(float(value(x,y,p)-theoretical+err))
            if abs(lowest-theoretical)>1.e-10 or min(deltas)<-1.e-10:
                flags.append([p,n])
            checks.append(dict(p=p,bound=theoretical,minimum=lowest,
                               mismatched_min_slack=min(deltas)))
        # These are finite samples, not identities for random denominators.
        x = alternating
        v = []
        for _ in range(128):
            a,b = x+.5*rng.standard_normal((2,n))
            v.append(1+value(a-a.mean(),b-b.mean(),1/3)/(a.mean()*b.mean()))
        data.append(dict(n=n,bounds=checks,noise_mean=float(np.mean(v)),
            noise_rms=float(np.mean((np.array(v)-2/3)**2)**.5),
            finite_below=int(np.sum(np.array(v)<2/3)),
            different_channels=value(block,2-block,1/3),
            no_centre=value(alternating,alternating,0.),
            subtraction_bias=1+(value(x,x,1/3)-1)/.7,
            correlated_noise=1+value(np.roll(block,1)-1,1-np.roll(block,1),1/3)))
    return dict(records=data,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_passive")
    if part.startswith("records"):
        return records(int(part[7:]))
    if part=="estimator":
        return estimator()
    if part=="split":
        k1,k2 = split(K,1.)
        total = 0.
        increments,energies = [],[]
        for target in (k1,k2):
            def speed(t):
                return exp(total+quad(profile,0,t,epsabs=1.e-14)[0])
            energies.append(.5*quad(lambda t:speed(t)*profile(t),0.,D,epsabs=1.e-14)[0])
            increments.append(log(1+2*target/exp(total)))
            total += increments[-1]
        err = max(abs(increments[0]-increments[1]),abs(k1-energies[0]),abs(k2-energies[1]))
        return dict(energies=energies,increments=increments,formula=[k1,k2],
                    flags=[] if err<1.e-12 else ["split"])
    if part=="cost":
        rows,flags = [],[]
        for frac in (0.,.001,.01,.05,.1):
            delta = K*frac
            defect = [1-returned(K,delta,w)/returned(K,0.,0.)-cost(K,delta,1.)
                      for w in (0.,.0001,.001)]
            if abs(defect[0])>1.e-12 or min(defect[1:])<0.:
                flags.append(frac)
            rows.append(dict(fraction=frac,loss_floor=cost(K,delta,1.),excess=defect))
        return dict(rows=rows,flags=flags)
    d = int(part[1:])
    rows = [benchmark(d,t,n) for t in (0.,13.125) for n in (32,64)]
    return dict(rows=rows,flags=[] if max(x["worst"] for x in rows)<1.e-8 else ["superposition"])


def review(rows):
    results = {str(d):rows[f"d{d}"]["rows"][1]["ratio"] for d in DELAYS}
    source = [r for k in rows if k.startswith("records") for r in rows[k]["records"]]
    return dict(ratios=results,worst=max(x["worst"] for d in DELAYS for x in rows[f"d{d}"]["rows"]),
                mismatched_min_slack=min(z["mismatched_min_slack"] for r in source for z in r["bounds"]),
                finite_below={str(n):sum(z["finite_below"] for z in source if z["n"]==n)
                              for n in (256,4096)},flags=[])


if __name__=="__main__":
    run("observer-passive",PARTS,FILES,evaluate,review)
