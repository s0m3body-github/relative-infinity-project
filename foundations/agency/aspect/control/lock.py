"""Remove yesterday's confidence only at prediction time. Keep all fitted weights."""
from itertools import product
import numpy as np
from . import judgment as j, disrupt

PARTS = [f"{s}-{mode}-{p}" for s,mode,p in product(j.NAMES, ("main","center"), (1,4,16))]


def previous(x):
    h = len(x)//2
    return np.full(h,x[:h,2].mean()), x[h-2:-2,2]


def fixed(pair, mode, penalty):
    x,y,tr,_ = disrupt.features(pair,mode)
    width = (x.shape[1]-2)//2
    models = [(n, j.fit(x[tr,:n], y[tr], penalty)) for n in (2*width+1, 2*width+2)]
    actual = x[~tr]
    out = []
    for missing in range(2):
        altered = actual.copy()
        values = []
        for d in pair:
            r = previous(d)
            values.extend((r[missing]-(2.5 if mode=="main" else r[0]))/1.5)
        altered[:, -2] = values
        altered[:, -1] = altered[:, width]*altered[:, -2]
        for n, w in models:
            out.append((j.loss(altered[:,:n]@w, y[~tr])-j.loss(actual[:,:n]@w, y[~tr])).mean())
    return out


def trial(part):
    s, mode, p = part.split("-")
    data = np.array([fixed(pair,mode,int(p)) for pair in j.source(s)])
    rng = np.random.default_rng(20261230)
    idx = rng.integers(len(data),size=(10000,len(data)))
    stats = np.vstack([data.mean(0),np.quantile(data[idx].mean(1),[.025,.975],axis=0)])
    return dict(zip(("mean_common","mean_interaction","lag_common","lag_interaction"),stats.T.tolist()))


def review(rows):
    return dict(flags=[], comparisons={p:rows[p] for p in PARTS if p.endswith("-4")})
