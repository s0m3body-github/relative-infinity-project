"""Interpolate measured visit projections and predict whole receiver series."""
from functools import lru_cache
import sys
import numpy as np
from . import influence, composite as m, beam
from rip_queue.science import evidence, verdict

STEPS = 513
LEVELS = (0., .25, .5, .75, .9, .97, .99, 1., 1.01, 1.03, 1.1, 1.25, 1.5, 1.75, 2.)
BASES = ("constant", "linear", "quadratic")
KEYS = ("screen", "visit", "band", "epoch")


def mix(matrices, strength):
    # With a normalized slope, a Gaussian variance v removes v/(1+v)
    # of its squared projection. Above 1 release the slope completely
    # and remove a fraction of the orthogonal quadratic projection.
    i = int(strength > 1)
    f = strength - i
    return (1-f)*matrices[i] + f*matrices[i+1]


def fit(g):
    norms = np.sqrt(np.diag(g)[:11])
    h = g[:11,:11] / norms[:,None] / norms
    z = g[:11,-1] / norms
    s = np.linalg.eigvalsh(h)
    if s[0] <= s[-1]*1e-14:
        raise ValueError("unidentifiable free orbit")
    return float(g[-1,-1] - z @ np.linalg.solve(h,z)), float(np.log(s).sum()+2*np.log(norms).sum())


@lru_cache(None)
def reference(strength):
    data = influence.load()
    blocks = mix([data[k][0] for k in BASES], strength)
    records = data["linear"][1]
    assert len(records) == len(blocks) == 30
    ids = list(range(11))+[blocks.shape[-1]-1]
    small = blocks[:,ids,:][:,:,ids]
    total, volume = fit(small.sum(axis=0))
    def predict(group):
        labels = np.array(group)
        score = 0.
        for value in np.unique(labels):
            train, vol = fit(small[labels != value].sum(axis=0))
            score += total - train + volume - vol
        return float(score)
    return dict(screen=total + m.tied.LIMIT11,
                visit=predict(range(30)),
                band=predict([r["band"] for r in records]),
                epoch=predict([int((r["mjd"]-57405)//365.25) for r in records]))


def compare(w, co, robust, legacy, j):
    use = robust & legacy
    use[-1] = False
    idx = np.r_[np.flatnonzero(use), j]
    v = np.column_stack((w[idx,2:13], co[idx], np.ones(len(idx))))
    y = [np.sum((v @ influence.load()[k][0].sum(axis=0))*v, axis=1) for k in BASES]
    scores = np.stack([mix(y, level) for level in LEVELS])
    assert np.max(np.diff(scores,axis=0)) < 1e-3
    diff = scores[:,:,None] - np.array([[reference(q)[k] for k in KEYS] for q in LEVELS])[:,None,:]
    wins = diff[:,:-1] <= 0
    all_four = wins.all(axis=2)
    return dict(eligible=len(idx)-1, counts=wins.sum(axis=1).tolist(),
                common=all_four.sum(axis=1).tolist(),
                stable=int(all_four[4:11].all(axis=0).sum()),
                worked_eligible=bool(use[j]), worked=diff[:,-1].tolist(),
                best=(diff[:,:-1].min(axis=1).tolist() if len(idx)>1 else None))


def packet(law, shape, radius, size=32768):
    I, error = m.epochs.stellar_table(law,shape,radius,size)
    models = {}
    for k in beam.e.ANGLES:
        p = m.f.grid(k,STEPS)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): {b: m.test(p,name,I,d,STEPS,b,diagnostic=compare) for b in m.BRANCHES}
                for d in m.tied.DISTANCES}
            m.report(9+len(models),29,"predict withheld bands, years and visits")
    return dict(key=[law,shape,radius],steps=STEPS,size=size,models=models,error=error)


def reduce(packets):
    cells=beam.collect(packets,"drift",STEPS)
    def summary(rows):
        bounds=[r["best"] for r in rows if r["best"]]
        example=rows[list(beam.e.stars.GRID).index(("stress","smooth",120))]
        return dict(eligible=sum(r["eligible"] for r in rows),
                    stable=sum(r["stable"] for r in rows),
                    best=np.min(bounds,axis=0).tolist() if bounds else None,
                    worked=example["worked"],worked_eligible=example["worked_eligible"],
                    counts=np.sum([r["counts"] for r in rows],axis=0).tolist(),
                    common=np.sum([r["common"] for r in rows],axis=0).tolist())
    return dict(levels=LEVELS,order=KEYS,reference=[reference(q) for q in LEVELS],
                models={k:{str(d):{b:summary([r[k][str(d)][b] for r in cells])
                        for b in m.BRANCHES} for d in m.tied.DISTANCES} for k in m.epochs.KEYS})


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        import unittest
        from . import test_drift
        result=unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_drift))
        if not result.wasSuccessful():
            raise ValueError("drift reference test")
        evidence("tests",dict(checks=result.testsRun))
        verdict("diagnostic")
    else:
        beam.dispatch("drift",packet,reduce)
