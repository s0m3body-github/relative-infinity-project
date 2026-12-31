"""Try to break the proposed positive-link bounds with random and adversarial nonnegative link rules."""
from itertools import permutations,product
from math import cos,pi,sin
from pathlib import Path
import numpy as np
from scipy.optimize import nnls
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from .bound import alpha

HERE = Path(__file__).parent
SOURCES = {"attack.py":sha(HERE/"attack.py"),"bound.py":sha(HERE/"bound.py")}
SEED,RULES,GRID = 20270110,6000,24


def orbit(key):
    return np.array(sorted({tuple(s*v for s,v in zip(sg,p)) for p in permutations(key) for sg in product((-1,1),repeat=3)}),float)


def zone(count):
    g = pi*np.arange(count+1)/count
    return np.stack(np.meshgrid(g,g,g,indexing="ij"),axis=-1).reshape(-1,3)


def cubic_rules(rng,k):
    """Random nonnegative weights on cubic orbits. Cubic symmetry gives the isotropic second moment."""
    worst_product,worst_lag,rows = np.inf,np.inf,0
    for _ in range(RULES):
        reach = int(rng.integers(1,6))
        keys = {tuple(sorted(rng.integers(0,reach+1,size=3))) for _ in range(int(rng.integers(1,7)))}-{(0,0,0)}
        if not keys:
            continue
        links,weights = [],[]
        for key in keys:
            o = orbit(key)
            links.append(o)
            weights.append(np.full(len(o),rng.exponential()*rng.choice((1.,.1,.01))/len(o)))
        links,weights = np.concatenate(links),np.concatenate(weights)
        n2 = (links**2).sum(axis=1)
        weights *= 6/(weights*n2).sum()
        m = float((weights*n2*n2).sum())
        Z = float(((1-np.cos(k@links.T))@weights).max())     # a grid maximum is a lower estimate of the true peak
        worst_product,worst_lag,rows = min(worst_product,m*Z),min(worst_lag,m/240-(4/Z)/24),rows+1
    return dict(rules=rows,smallest_product_on_grid=worst_product,smallest_lag_on_grid=worst_lag)


def general_rules(rng):
    """Rules without cubic symmetry: random links with weights solved to give the isotropic second moment. Checks the
    spherical-average step directly, which the proof needs for any directions."""
    a = alpha()
    A = 1-sin(a)/a
    worst,count = np.inf,0
    for _ in range(4000):
        half = rng.integers(-4,5,size=(int(rng.integers(10,30)),3))
        half = half[(half!=0).any(axis=1)]
        d = np.concatenate([half,-half]).astype(float)
        # Find nonnegative weights with sum w d d^T = 2 I by projected least squares on the six moment equations.
        M = np.stack([d[:,i]*d[:,j] for i in range(3) for j in range(i,3)])
        rhs = np.array([2.,0,0,2.,0,2.])
        scale = rng.exponential(size=len(half))+.05
        half_w,residual = nnls(M[:,:len(half)]*scale*2,rhs)       # random column scaling picks different feasible rules
        if residual>1e-9:
            continue
        w = np.concatenate([half_w*scale,half_w*scale])
        n2 = (d**2).sum(axis=1)
        m = float((w*n2*n2).sum())
        R = (m/6)**.5
        u = rng.normal(size=(4000,3))
        u /= np.linalg.norm(u,axis=1,keepdims=True)
        S = (1-np.cos((a/R)*u@d.T))@w
        exact = float((w*(1-np.sinc(a*np.sqrt(n2)/R/pi))).sum())
        worst,count = min(worst,exact*m-36*A),count+1
        assert abs(S.mean()-exact)<.05*max(1.,exact)
    return dict(rules=count,smallest_margin_of_spherical_mean_times_m_over_36A=worst if count else None)


def aliasing():
    """The rounding identity E[exp(ikD)|x] = sum_j sinc^2((k+2 pi j)/2) exp(i(k+2 pi j)x) on a grid."""
    worst = 0.
    j = np.arange(-4000,4001)
    for k in np.linspace(-3,3,13):
        for x in np.linspace(0,.999,11):
            left = (1-x)+x*np.exp(1j*k)
            right = (np.sinc((k+2*pi*j)/(2*pi))**2*np.exp(1j*(k+2*pi*j)*x)).sum()
            worst = max(worst,abs(left-right))
    return dict(largest_difference=worst,terms=len(j))


def descent(rng,k):
    """Adversarial search: minimise m Z over weights on all cubic orbits within reach 3 by random coordinate moves."""
    keys = sorted({tuple(sorted(map(abs,d))) for d in product(range(-3,4),repeat=3) if any(d)})
    tables = [(1-np.cos(k@orbit(key).T)).sum(axis=1) for key in keys]
    n2 = np.array([sum(v*v for v in key) for key in keys],float)
    size = np.array([len(orbit(key)) for key in keys],float)
    T = np.stack(tables,axis=1)
    def value(w):
        w = w*6/(w*size*n2).sum()
        return float((w*size*n2*n2).sum()*(T@w).max())
    best = np.inf
    for start in range(12):
        w = rng.exponential(size=len(keys))
        v = value(w)
        for it in range(6000):
            trial = w.copy()
            i = rng.integers(len(keys))
            trial[i] = max(0.,trial[i]*np.exp(rng.normal()*.3)+(rng.random()<.05)*rng.exponential()*.01)
            tv = value(trial)
            if tv<v:
                w,v = trial,tv
        best = min(best,v)
    return dict(orbits=len(keys),smallest_product_on_grid=best)


if __name__=="__main__":
    rng = np.random.default_rng(SEED)
    k = zone(GRID)
    a = alpha()
    evidence("summary",dict(sources=SOURCES,bound=36*(1-sin(a)/a),lag_bound=1/120,cubic=cubic_rules(rng,k),general=general_rules(rng),
                            aliasing=aliasing(),descent=descent(rng,k),
                            scope="Attempts to find a counterexample. Grid maxima underestimate the true peak by a little, so a grid product "
                                  "slightly under the bound would need a finer scan before it counts. No counterexample is no proof."))
    verdict("diagnostic")
