"""Preserve common S2 timing, optical assumptions, seed blocks and fitted nuisances."""
from functools import lru_cache,partial
import json
import sys
import unittest
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from ... import star
from .. import compare
from . import law

PAIR=("half","negative-half")


@lru_cache(maxsize=32)
def plane(name,p):
    return star.d.plane("alternating",p,2.e-12,material=partial(law.flow,name))


def solve(a,name,start):
    if name not in PAIR:
        raise ValueError(name)
    def orbit(p,t):
        return star.orbit(p,t,at=plane(name,tuple(p[:5])))
    return star.fit_early(a,name,start,trajectory=orbit,clock_fn=law.rate)


def checks():
    from . import test_paired,test_family,test_dispatch
    from .. import test_stellar
    from ... import test_star
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
            for m in (test_paired,test_family,test_dispatch,test_stellar,test_star))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("trajectory checks")


def review():
    plan=json.loads((compare.HERE/"families/paired.json").read_text())
    refs=[next(r for r in compare.PLAN[g] if r["study"]==key) for g,key in
          (("comparators","progress-star-0"),("studies","progress-motion"))]
    groups={}
    hashes={}
    for item in [*refs,plan]:
        data,hashes[item["score"]]=compare.verified(item)
        groups[item["study"]]=data["panels"]
    out={}
    for k in star.CASES:
        ref,original,panel=[groups[i["study"]][k] for i in [*refs,plan]]
        steps=[compare.match_inputs(panel,x) for x in (ref,original)]
        rows=compare.compare_scores(dict(gr=ref["gr"],quadratic=original["smooth"],
                   half=panel["half"],negative_half=panel["negative-half"]))
        out[k]=dict(covariance_ulps=steps,rows=rows)
    return dict(cases=out,inputs=hashes)


if __name__=="__main__":
    tag=sys.argv[1]
    if tag=="score":
        checks()
        packets,hashes=parents("progress-fraction")
        panels=star.reduce(packets,None,laws=PAIR)
        evidence("fraction",dict(panels=panels,inputs=hashes))
    elif tag=="review":
        evidence("comparison",review())
    elif tag=="pilot":
        checks()
        evidence("pilot",star.batch(None,0,size=1,laws=PAIR,solver=solve))
    else:
        evidence("star",star.batch(None,int(tag),laws=PAIR,solver=solve))
    verdict("diagnostic")
