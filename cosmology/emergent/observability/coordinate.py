"""Exhaustive single and two-coordinate comparison on existing last-shot records."""
import itertools
from fractions import Fraction
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor, anchor, readout, sequence as q


def loc(i):
    return [2+(i//2)/8,"velocity" if i%2 else "displacement"]


def main():
    data,ids = parents("observability-anchor-run")
    runs = {p["part"]:files["reading.json"] for p,files in data}
    assert sorted(runs)==sorted(anchor.grid())
    inputs = anchor.sources()
    assert all(r["sources"]==inputs for r in runs.values())
    coverage = readout.load("coverage_results.json")
    assert set(ids)==set(coverage["inputs"])
    panel = coverage["panels"]["8"]
    assert panel["usable"]==panel["cases"]==144
    extra = readout.load("mesh_results.json")["records"]
    traces,radii = {},{}
    for key,v in panel["details"].items():
        s = key.split("_")[-1]
        if "256_"+key[:-1] in extra:
            packet = extra["256_"+key[:-1]]
        else:
            packet = runs[key[:-2]+"_fine"]
        row = packet["rows"][s]
        assert not row["wave"]["blocked"] and not row["stage"]["blocked"]
        traces[key] = q.old.signals(row)[16:].reshape(-1)
        radii[key] = v["radii"][-1]
    pairs = [(a,b) for a,b in itertools.combinations(sorted(traces),2)
             if q.products(a.split("_")[-1])!=q.products(b.split("_")[-1])]
    signed = np.array([traces[a]-traces[b] for a,b in pairs])
    margin = abs(signed)-np.array([radii[a]+radii[b] for a,b in pairs])[:,None]
    def event(indices):
        v = margin[:,indices].max(axis=1)
        p = int(v.argmin())
        a,b = pairs[p]
        return dict(indices=indices,channels=[loc(i) for i in indices],pair=[a,b],
                    margin=float(v[p]),overlapping=int(np.count_nonzero(v<=0)),
                    signed=[float(signed[p,i]) for i in indices],
                    radii=[radii[a],radii[b]])
    singles = [event([i]) for i in range(66)]
    double = [event([i,j]) for i in range(66) for j in range(i+1,66)]
    def best(rows):
        return max(rows,key=lambda x:x["margin"])
    same = [z for z in double if z["indices"][0]//2==z["indices"][1]//2]
    both_v = [z for z in double if all(i%2 for i in z["indices"])]
    top = best(double)
    # Certify every single-coordinate obstruction and every pair in the
    # selected design using exact differences of archived binary floats.
    def residual(a,b,i):
        return (abs(Fraction(float(traces[a][i]))-Fraction(float(traces[b][i])))
                -Fraction(radii[a])-Fraction(radii[b]))
    def exact(z):
        return min(max(residual(a,b,i) for i in z["indices"]) for a,b in pairs)
    n = sum(residual(*z["pair"],z["indices"][0])<=0 for z in singles)
    assert abs(best(singles)["margin"]-panel["intervals"]["single"]["margin"])<1e-14
    flags = []
    for z in [top,best(same),best(both_v),same[-1]]:
        z["checked"] = float(exact(z))
        if abs(z["checked"]-z["margin"])>1e-14:
            flags.append("rounding")
    evidence("summary",dict(flags=flags,inputs=ids,pairs=len(pairs),singles=singles,
                             single=best(singles),obstructions=n,best=top,
                             pairs_checked=len(double),positive=sum(z["margin"]>0 for z in double),
                             same_time=best(same),same_time_positive=sum(z["margin"]>0 for z in same),
                             terminal=same[-1],velocity=best(both_v),same_time_list=same,
                             sources={**inputs,**{f:sha(rotor.AREA/f) for f in
                                      ("coverage_results.json","mesh_results.json","coordinate.py")}}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
