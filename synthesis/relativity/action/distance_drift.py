"""Cross the observation model with the distance and Galactic calibration."""
import sys
import unittest
from itertools import product
import numpy as np
from rip_queue.science import evidence, verdict
from . import drift as d, composite as m, epochs as e, test_distance_drift

AXIS = list(product([*e.MARKERS, *(i/20 for i in range(165,176)),
                     *(i/20 for i in range(242,325))], (0,3,4)))
ORDER = ("eligible","constant","slope90","linear","curve10","stable","linear_screen",
         "linear_visit","linear_band","linear_year")


def diagnostic(*args):
    v=d.compare(*args)
    return [v["eligible"],*(v["common"][i] for i in (0,4,7,10)),v["stable"],*v["counts"][7]]


def packet(law,shape,radius,solution):
    I,err=e.stellar_table(law,shape,radius)
    p=m.f.grid(solution,d.STEPS)
    counts=[]
    for i,setting in enumerate(AXIS):
        counts.append([[
            m.test(p,name,I,setting,d.STEPS,b,diagnostic=diagnostic)
            for b in m.BRANCHES] for name in e.e.MODELS])
        m.report(i+10,9+len(AXIS),"distance, Galactic field and timing transfer")
    return dict(key=[law,shape,radius,solution],steps=d.STEPS,error=err,counts=counts)


def reduce(packets):
    todo={(a,b,c,k) for a,b,c in e.stars.GRID for k in e.e.ANGLES}
    shape=(len(AXIS),len(e.e.MODELS),len(m.BRANCHES),len(ORDER))
    data={k:np.zeros(shape,dtype=np.int64) for k in e.e.ANGLES}
    stars={k:np.zeros(shape[:-1]+(2,),dtype=np.int64) for k in data}
    for params,files in packets:
        r=files["distances.json"]
        key=tuple(params[k] for k in ("law","shape","radius","solution"))
        if key not in todo or tuple(r["key"])!=key or r["steps"]!=d.STEPS:
            raise ValueError("unexpected distance packet")
        todo.remove(key)
        k=key[-1]
        z=np.asarray(r["counts"],dtype=np.int64)
        if z.shape!=shape or np.any(z<0) or np.any(z>z[...,:1]) or np.any(z[...,5]>z[...,3]):
            raise ValueError("inconsistent scores")
        data[k]+=z
        stars[k]+=(z[...,[3,5]]>0)
    if todo:raise ValueError("incomplete grid")
    return dict(axis=AXIS,markers=e.records.sightline()["markers"],laws=list(e.e.MODELS),
                calibration=m.BRANCHES, order=ORDER,steps=d.STEPS,
                counts={str(k):a.tolist() for k,a in data.items()},
                stars_linear_stable={str(k):a.tolist() for k,a in stars.items()})


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("action-distance-drift")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_distance_drift)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("distance control")
        if sys.argv[1]=="check":
            evidence("checks",dict(axes=AXIS,labels=ORDER))
        else:
            evidence("distances",packet(sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])))
    verdict("diagnostic")
