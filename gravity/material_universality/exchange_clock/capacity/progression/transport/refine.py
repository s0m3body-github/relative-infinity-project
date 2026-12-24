"""Independently refine the trapped motion and ramp integration on every driven grid point."""
import sys
import unittest
import numpy as np

from rip_queue.science import evidence, verdict
from . import ramp as r

IDS = [i for i,(_,model,_,_) in enumerate(r.GRID) if model!="phase"]
RES = ((36,128),(52,128),(52,256),(68,256))


def delta(a,b,c,d):
    change = abs(a["long"]-c["long"])
    return dict(all=float(max(abs(x-c[k]).max() for k,x in a.items())),
                width=float(abs(b-d).max()),centre=float(change[:,6].max()),
                outer=float(change[:,11].max()),long=float(change.max()))


def packet(i):
    idx = IDS[i]
    q = r.spec(idx)
    gap,levels = [],[]
    for n,steps in RES:
        y,w,info = r.run(q,n,steps)
        if levels:
            gap.append(delta(prev,pw,y,w))
        levels.append(dict(info=info,score=r.assess(y,w)))
        prev,pw = y,w
    levels[-1].update(panels={k:x.tolist() for k,x in y.items()},widths=w.tolist())
    return dict(block=idx,setting=q,reports=levels,gaps=gap)


def reduce(packets,expected=None):
    todo = set(range(len(IDS)) if expected is None else expected)
    group = {}
    trends = []
    joint = []
    for params,files in packets:
        i = int(params["block"])
        x = files["refine.json"]
        idx = IDS[i]
        q = r.spec(idx)
        if i not in todo or x["block"]!=idx or x["setting"]!=q:
            raise ValueError("unexpected refinement")
        todo.remove(i)
        reports = x["reports"]
        if [(a["info"]["axial_levels"],a["info"]["parts"]) for a in reports]!=list(RES):
            raise ValueError("missing resolution")
        z = reports[-1]
        trends.append(dict(block=idx,setting=q,nominal=z["score"][0],gaps=x["gaps"],
                     excitation=z["info"]["ground"],ramsey=z["info"]["ramsey_static"]))
        name = "/".join(q[k] for k in ("apparatus","model","law"))
        for j,s in enumerate(z["score"]):
            if s["kept"]==21 and s["centre_ok"]:
                joint.append([idx,j,s["missed"],[a["score"][j]["kept"] for a in reports],
                              [a["score"][j]["centre_ok"] for a in reports]])
            for mode in ("nominal","forward"):
                if mode=="nominal" and (q["bias"]!=0 or j!=0):
                    continue
                group.setdefault(name+"/"+mode,[]).append((x,j,s))
    if todo or not trends:
        raise ValueError("missing blocks")
    chosen = {}
    for key,allrows in group.items():
        allrows.sort(key=lambda t:(t[0]["block"],t[1]))
        rms = np.array([s["scores"][:2] for x,j,s in allrows])
        penalty = (rms/rms.min(axis=0)).max(axis=1)
        x,j,_ = allrows[int(penalty.argmin())]
        chosen[key] = dict(choice=r.candidate(x,j),gaps=x["gaps"],count=len(allrows),
                           ties=int((penalty<=penalty.min()+1.e-12).sum()))
    return dict(trends=trends,chosen=chosen,joint=joint)


if __name__=="__main__":
    block = sys.argv[1]
    if block=="test":
        from . import test_refine
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_refine)).wasSuccessful():
            raise AssertionError("refinement tests")
        i = IDS.index(r.GRID.index(("walk","linear",("shared",.05),0.)))
        evidence("preview",reduce([(dict(block=i),{"refine.json":packet(i)})],[i]))
    elif block=="score":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("walk-refine")
        evidence("refine",dict(reduce(packets),inputs=hashes))
    else:
        evidence("refine",packet(int(block)))
    verdict("diagnostic")
