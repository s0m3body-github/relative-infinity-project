"""Exercise the pixel reduction on measured controls and a separate, shortened drive."""
from itertools import product
from unittest.mock import patch
import numpy as np
from rip_queue.study_inputs import load
from rip_queue.science import evidence, verdict
from . import review, paths, analysis
from .... import study as s, dynamics as c


def existing():
    # An artificial null switch must reproduce all constant-spread scores
    # regardless of the order selected. Use real archived frames on both ends.
    spec=review.required("early")
    packets,hashes=load(spec)
    stored=review.archives("early",packets,spec)
    report={}
    for d,old in stored.items():
        new={law:{str(i)+"/"+str(j):dict(pixels=old[i][law]["pixels"],steps=1,
              work=dict.fromkeys(s.PREPS,0.)) for i,j in product(paths.OFFSETS,repeat=2)}
              for law in ("wave","local")}
        readings=review.evaluate(d,new,old)
        report[d]={}
        for law,r in readings.items():
            for case in r["cases"].values():
                for label in ("cycle-reverse","redraw-fixed","opposite-fixed"):
                    if abs(case["contrasts"][label]["fit"])>2.e-5:
                        raise ValueError("order signal with identical continuations")
            report[d][law]=r["cases"]["equal"]["policies"]["fixed"]["fit"]
    return stored["5"],hashes,report


def miniature(old):
    # The same preparation recurs in independent sectors. Cache it only in this test.
    prep,settings=c.prepare,paths.settings
    def short(p,d):
        return dict(settings(p,d),duration=.10)
    cache={}
    def cached(g,keep,count):
        key=(g.l,g.k)
        if key not in cache:
            cache[key]=prep(g,keep,count)
        return cache[key]
    grid=dict(drive=["5"],start=["-3","0","3"],mode=["pair"],twist=["-0.5","0.5"],
              block=[str(i) for i in range(s.KEEP//s.WIDTH)])
    with patch.object(paths,"settings",short),patch.object(c,"prepare",cached):
        inputs=[]
        for row in product(*grid.values()):
            params=dict(zip(grid,row,strict=True))
            inputs.append((params,dict(**{"exposure.json":paths.run("mirror",*row)})))
        new=analysis.aggregate("mirror",inputs,test_grid=grid)["5"]
        result=review.evaluate("5",new,old,mirror=True)
        for law in ("wave","local","zero"):
            for p in s.PREPS:
                r=result[law]["cases"][p]["contrasts"]["cycle-reverse"]
                if not np.isfinite(r["fit"]) or abs(r["camera"][1])>2.e-5:
                    raise ArithmeticError("unphysical contrast before depth switch")
    return dict(test_only=True,period_ms=.10,sectors=len(inputs),methods=sorted(result))


if __name__=="__main__":
    old,inputs,control=existing()
    evidence("validation",dict(inputs=inputs,null_switch=control,miniature=miniature(old)))
    verdict("pass")
