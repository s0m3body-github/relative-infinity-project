"""Fit idle amplitudes directly with nonnegative phase spectra. All data stay on their original scale."""
from functools import partial
import numpy as np
from scipy.optimize import nnls
from . import exchange as e


def infer(n,z,timing,sensor,y,u,single_width,spread):
    V = np.stack(e.kernel(n,z,timing,"idle",np.array([0.])),axis=1)[0].reshape(u.size,-1)/2.
    H = np.repeat(np.eye(2),n.size,axis=0)
    scales = np.maximum(1.,np.max(V,axis=0))
    V /= scales
    seed = e.infer(n,z,timing,sensor,y,u,single_width)
    seed[:,2:] *= scales
    u = u.ravel()
    width = single_width.ravel()
    def state(x):
        L = V@x[2:]
        m = np.exp(-H@x[:2]-e.attenuation(L,spread))
        return L,m,e.display(m,width,sensor)
    out = []
    ridge = np.eye(len(z)+2)*1.e-5
    for theta,obs in zip(seed,y,strict=True):
        target = obs.ravel()
        for _ in range(16):
            L,m,obs0 = state(theta)
            residual = (obs0-target)/u
            score = residual@residual
            slope = (e.display(m+1.e-6,width,sensor)-e.display(np.maximum(0.,m-1.e-6),width,sensor))/2.e-6
            scale = np.ones_like(L) if spread=="gaussian" else 1/(1+L/{"broad":1.,"narrow":4.}[spread])
            jac = np.column_stack([H,V*scale[:,None]])*(slope*m/u)[:,None]
            cand,_ = nnls(np.vstack([jac,ridge]),np.concatenate([jac@theta+residual,
                          np.zeros(len(theta))]),maxiter=5000)
            for h in range(12):
                x = theta+(cand-theta)*(.5**h) if h else cand
                diff = (state(x)[2]-target)/u
                updated = diff@diff
                if updated<score:
                    theta=x
                    break
            if score-updated<1.e-7:
                break
        out.append(theta)
    out = np.asarray(out)
    out[:,2:] /= scales
    return out


def run(spread,**params):
    return e.run(**params,calibrate=partial(infer,spread=spread),spread=spread)


def reduce(rows):
    # Keep the original grouping for resolution comparisons.
    data = e.reduce(rows,e.PRIMARY+"/gaussian")
    data["alternatives"] = {k:v for k,v in rows.items() if k.startswith(e.PRIMARY+"/")}
    return data
