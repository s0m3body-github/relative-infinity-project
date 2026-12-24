"""What can any mixture of per-atom phases explain on one common preparation?"""
from itertools import product
import sys
import unittest

import numpy as np
from scipy.optimize import linprog

from rip_queue.science import evidence, verdict
from . import ramp, protocol
from .. import vibration as v

LOSSES = (0.,.01,.02,.04,.06,.10,.15,.24,.34,1.)
GRID = tuple((j*.015,p,inv) for j,p,inv in product(range(-8,9),LOSSES,v.OUT)
             if inv=="long" or j)
TESTS = ("protected_centre","return","protected_return","all")
LABELS = [f"{k}/{j-len(v.t.OBS[k])//2}" for k in v.t.PANELS
          for j in range(len(v.t.OBS[k]))]


def response(phases,bias,loss,inverse):
    """One constant relative phase per shift for a given atom, even on the way back."""
    phi = np.asarray(phases)
    kappa = np.exp(1j*phi)
    def mix(y,scale):
        c = v.t.s.rotation(scale*.75*np.pi*(1+bias))
        return c@y@c.T

    def shift(y,direction,random=False):
        batch,m = y.shape[:2]
        out = np.zeros((batch,m+1,m+1,2,2),complex)
        for i,j in product(range(2),repeat=2):
            a = int(direction*(1-2*i)>0)
            b = int(direction*(1-2*j)>0)
            if random:
                if i==j:
                    out[:,a:a+m,b:b+m,i,j] = y[:,:,:,i,j]*np.eye(m)
            else:
                z = y[:,:,:,i,j]
                if i!=j:
                    z = z*((1-loss)*kappa**(i-j))[:,None,None]
                out[:,a:a+m,b:b+m,i,j] = z
        return out

    def position(y):
        z = np.trace(y,axis1=-1,axis2=-2).diagonal(axis1=1,axis2=2).real
        if np.max(abs(z.sum(axis=1)-1))>1.e-10 or z.min() < -1.e-10:
            raise ArithmeticError("invalid histogram")
        return z

    result = {}
    for key,psi in (("1D",(1,1j)),("1E",(0,1)),("1G",(1,1j))):
        state = np.outer(psi,np.conjugate(psi))/np.linalg.norm(psi)**2
        y = np.tile(state,(len(phi),1,1,1,1))
        for i in range(6):
            y = shift(mix(y,1/3 if key=="1G" else -1),(-1)**i,key=="1G")
        result[key] = position(y)
        if key=="1D":
            for panel,a in v.t.s.PANELS.items():
                vec = np.asarray(a)/np.linalg.norm(a)
                result[panel] = (vec.conj()@y@vec).diagonal(axis1=1,axis2=2).real
            for i in reversed(range(6)):
                y = mix(shift(y,-(-1)**i),1 if inverse=="long" else -1/3)
            result["4B"] = position(y)
    return result


def minimax(signed,labels,n):
    """Minimize the largest absolute residual in quoted statistical errors."""
    coeff = np.fft.fft(signed,axis=1)/32
    # Every density-matrix path has frequency at most the number of shifts.
    k = np.rint(np.fft.fftfreq(32)*32).astype(int)
    if np.max(abs(coeff[:,abs(k)>12]))>1.e-9:
        raise ArithmeticError("unexpected harmonics")
    padded = np.zeros((len(labels),n),complex)
    padded[:,k] = coeff
    values = np.fft.ifft(padded,axis=1).real*n
    blocks = np.vstack((values,-values))
    # Solve the small-variable dual. HiGHS returns the primal weights as marginals.
    cost = np.zeros(len(blocks)+1)
    cost[-1] = -1
    result = linprog(cost,A_ub=np.column_stack((-blocks.T,np.ones(n))),b_ub=np.zeros(n),
        A_eq=[np.r_[np.ones(len(blocks)),0.]],b_eq=[1.],
        bounds=[(0,None)]*len(blocks)+[(None,None)],method="highs",
        options={"primal_feasibility_tolerance":1.e-9,"dual_feasibility_tolerance":1.e-9})
    if not result.success:
        raise ArithmeticError(result.message)
    w = np.maximum(0.,-result.ineqlin.marginals)
    w /= w.sum()
    support = np.flatnonzero(w)
    dual = np.maximum(0.,result.x[:-1])
    dual /= dual.sum()
    lam = dual[:len(labels)]-dual[len(labels):]
    # The tangent vanishes at a minimum of the smooth periodic dual polynomial.
    # Bound its curvature by the Fourier triangle inequality.
    correction = float(abs((lam@coeff)*k**2).sum()*(np.pi/n)**2/2)
    lo = float((lam@values).min())-correction-1.e-8
    signed_mix = values@w
    hi = float(abs(signed_mix).max())
    if not np.isfinite([hi,lo]).all() or lo>hi+1.e-8 or abs(hi+result.fun)>1e-5:
        raise ArithmeticError("unverified optimization")
    return dict(n=n,lower=lo,upper=hi,curvature_allowance=correction,
        classification="excluded" if lo>2 else "witness" if hi<=2+1.e-10 else "open",
        phase_index=support.tolist(),weights=w[support].tolist(),
        dual={labels[i]:float(lam[i]) for i in np.flatnonzero(lam)},
        signed=dict(zip(labels,signed_mix.tolist())),
        second_harmonic=float(abs(w@np.exp(4j*np.pi*np.arange(n)/n))))


def packet(i):
    bias,loss,inverse = GRID[i]
    nodes = np.arange(32)*np.pi/16
    raw = response(nodes,bias,loss,inverse)
    values = np.concatenate([raw[k] for k in v.t.PANELS],axis=1).T
    obs = np.concatenate([v.t.OBS[k] for k in v.t.PANELS])
    bars = np.concatenate([v.BAR[k] for k in v.t.PANELS])
    keep = np.concatenate([v.KEEP[k] for k in v.t.PANELS])
    if keep.sum()!=21 or len(obs)!=76 or np.isfinite(bars).sum()!=75:
        raise ValueError("observable list")
    back = np.array([label.startswith("4B/") for label in LABELS])
    masks = (keep | (np.array(LABELS)=="4B/0"),back,keep|back,np.isfinite(bars))
    results = {}
    for name,mask in zip(TESTS,masks):
        signed = (values[mask]-obs[mask,None])/bars[mask,None]
        labels = np.asarray(LABELS)[mask].tolist()
        pairs = [minimax(signed,labels,n) for n in (256,1024)]
        z = pairs[-1]
        phases = np.asarray(z["phase_index"])*2*np.pi/z["n"]
        actual = response(phases,bias,loss,inverse)
        weighted = np.concatenate([z["weights"] @ actual[k] for k in v.t.PANELS])
        replay = (weighted[mask]-obs[mask])/bars[mask]
        np.testing.assert_allclose(replay,list(z["signed"].values()),atol=2.e-8,rtol=0.)
        results[name] = dict(bounds=pairs,return_check=protocol.compare(weighted[back]),
                            signed_all=(weighted-obs).tolist(),
                            lost=[str(k) for k,y in zip(LABELS,keep&(abs(weighted-obs)>2*bars+1e-13)) if y])
    return dict(i=i,setting=GRID[i],results=results)


def reduce(packets,expected=None):
    todo = set(range(len(GRID)) if expected is None else expected)
    group = {}
    for params,files in packets:
        i = int(params["block"])
        x = files["mixture.json"]
        if i not in todo or x["i"]!=i or tuple(x["setting"])!=GRID[i]:
            raise ValueError("phase mix changed")
        todo.remove(i)
        bias,loss,inv = GRID[i]
        for name in TESTS:
            rec = x["results"][name]
            coarse,fine = rec["bounds"]
            if coarse["lower"]>fine["upper"] or fine["lower"]>coarse["upper"]+1.e-7:
                raise ArithmeticError("disjoint intervals")
            for family in ("all", "static" if loss==0 else "noisy",
                           "unbiased" if bias==0 else "biased"):
                group.setdefault("/".join((inv,family,name)),[]).append((i,rec))
    if todo or not group:
        raise ValueError("incomplete phase study")
    summary = {}
    for key,items in group.items():
        def last(t):
            return t[1]["bounds"][-1]
        i,record = min(items,key=lambda t:(last(t)["upper"],t[0]))
        states = [last(t)["classification"] for t in items]
        summary[key] = dict(count=len(items),low=min(last(t)["lower"] for t in items),
                         high=last((i,record))["upper"],best=i,setting=GRID[i],example=record,
                         counts={k:states.count(k) for k in ("witness","excluded","open")})
    return dict(groups=summary,balanced=next((x["mixture.json"] for _,x in packets
        if tuple(x["mixture.json"]["setting"])==(0.,0.,"long")),None),labels=LABELS)


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_mixture
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_mixture)).wasSuccessful():
            raise AssertionError("moment tests")
        ids = [GRID.index(k) for k in [(0.,0.,"long"),(.015,.04,"short")]]
        evidence("preview",reduce([(dict(block=i),{"mixture.json":packet(i)}) for i in ids],ids))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("walk-mixture")
        evidence("mixture",dict(reduce(packets),inputs=hashes))
    else:
        evidence("mixture",packet(int(block)))
    verdict("diagnostic")
