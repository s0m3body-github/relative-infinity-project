"""Preserve original observation models while changing the material law."""
from functools import partial, lru_cache
import itertools
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from ... import star
from .. import mercury
from . import law

HERE=Path(__file__).parent


def stellar(name,panel):
    if name not in law.NEW or panel not in star.CASES:
        raise ValueError("unregistered law or calibration")
    a=star.joint.configuration(panel)
    control=json.loads((HERE/"baseline.json").read_text())["panels"][panel]["gr"]
    y=star.joint.observed(a)
    np.testing.assert_allclose(np.array(control["held"])-y,control["residual"],atol=1.e-10)
    def fit(rtol):
        @lru_cache(maxsize=32)
        def orbit(p):
            return star.d.plane("alternating",p,rtol,material=partial(law.flow,name))
        def trajectory(p,t):
            return star.orbit(p,t,at=orbit(tuple(p[:5])))
        return star.fit_early(a,name,star.fit.START,trajectory=trajectory,clock_fn=law.rate)
    z,_,base=fit(2.e-12)
    high,_,refined=fit(2.e-13)
    diff=z-control["held"]
    delta=z-high
    return dict(law=name,panel=panel,base=base,refined=refined,prediction=z.tolist(),
                residual=(z-y).tolist(),fine_residual=(high-y).tolist(),
                product_mas=float(max(abs(diff[:-19]))),product_kms=float(max(abs(diff[-19:]))),
                refinement_mas=float(max(abs(delta[:-19]))),refinement_kms=float(max(abs(delta[-19:]))))


def collect(mode,packets,names=law.NEW):
    index={}
    if mode=="orbit":
        axes=[names,star.CASES]
        keys=("law","panel")
    else:
        axes=[names,mercury.J2,mercury.GRID]
        keys=("law","shape","resolution")
    for p,files in packets:
        trial=files["forecast.json"]
        key=tuple(p[k] for k in keys)
        if key in index or any(trial[k]!=p[k] for k in keys):
            raise ValueError("wrong pairing")
        index[key]=trial
    if set(index)!=set(itertools.product(*axes)):
        raise ValueError("incomplete grid")
    if mode=="orbit":
        out={}
        for name in names:
            selected=[index[name,k] for k in star.CASES]
            out[name]={r["panel"]:{k:r[k] for k in ("product_mas","product_kms","refinement_mas",
                           "refinement_kms")} for r in selected}
        return dict(summary=out,primary={k:index[k,"primary"] for k in names})
    out={}
    for name in names:
        out[name]={}
        for shape in mercury.J2:
            a,b=[index[name,shape,res] for res in ("nominal","fine")]
            if a["dates"]!=b["dates"] or len(a["dates"])!=220 or len(a["stations"])!=13:
                raise ValueError("tracking dates")
            change=np.subtract(a["signed_m"],b["signed_m"])
            out[name][shape]=dict(nominal=a["late"],fine=b["late"],
                change=mercury.tr.stats(change),stations=[v["floor_m"] for v in b["stations"]],
                both_below=bool(a["below_raw430"] and b["below_raw430"]),
                neither_below=not (a["below_raw430"] or b["below_raw430"]))
    return dict(summary=out,raw430=a["raw430"],central={k:index[k,"central","fine"] for k in names})


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="repair":
        import unittest
        from . import test_dispatch, test_family
        suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
                                 for m in (test_dispatch,test_family))
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("trajectory dispatch")
        packets,hashes=parents("progress-family-solar")
        for _,files in packets:
            row=files["forecast.json"]
            if row["equation"]!=law.__name__ or row["perturbation_scale"] is not None:
                raise ValueError("wrong force")
        evidence("comparison",dict(**collect("solar",packets,("half",)),inputs=hashes))
    elif mode.endswith("-score"):
        mode=mode.removesuffix("-score")
        packets,hashes=parents("progress-family-"+mode)
        evidence("comparison",dict(**collect(mode,packets),inputs=hashes))
    elif mode=="orbit":
        evidence("forecast",stellar(*args))
    elif mode=="solar":
        evidence("forecast",mercury.simulate(*args,laws=law.NEW,equation=law.flow))
    else:
        raise ValueError("mode")
    verdict("diagnostic")
