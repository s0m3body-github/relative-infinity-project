"""Join the actual paired orbit scores. Never substitute nominal precision checks for resamples."""
import json
from pathlib import Path
import sys
import numpy as np

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps, parents
from rip_queue.science import evidence, verdict
from .. import star, composition
from .stellar import PAIR, match_lasers

HERE=Path(__file__).parent
PLAN=json.loads((HERE/"studies.json").read_text())


def verified(item):
    path=Path("/parents")/(item["score"]+".json")
    packet=json.loads(path.read_bytes())
    r=packet["run"]
    if (r["id"]!=item["score"] or r["revision"]!=item.get("score_revision",item["revision"])
            or r["recipe"]!=item["study"]+"-score" or r["status"]!="completed"
            or not verified_steps(r,packet["receipts"])):
        raise ValueError("wrong study parent")
    result,=packet["files"].values()
    data=result["data"]
    if len(data["inputs"])!=item["total"]-1:
        raise ValueError("missing predecessor")
    return data,sha(path)


def match_inputs(panel,other):
    """Only derived nonzero off-diagonal correlations use a floating-point tolerance."""
    if any(panel[k]!=other[k] for k in ("measured","errors")):
        raise ValueError("different stellar observations")
    a,b=(np.asarray(p["covariance"]) for p in (panel,other))
    n=len(panel["measured"])
    if any(m.shape!=(n,n) or not np.isfinite(m).all() or not np.array_equal(m,m.T)
           for m in (a,b)) or not np.array_equal(a.diagonal(),b.diagonal()) or (
           not np.array_equal(a==0,b==0)):
        raise ValueError("different stellar covariance structure")
    worst=float(np.max(np.abs(a-b)/np.spacing(np.maximum(abs(a),abs(b)))))
    if worst>8:
        raise ValueError(f"covariance differs by {worst} last-bit steps")
    return worst


def contrast(panel,reference,clock):
    for p in (reference,clock):
        match_inputs(panel,p)
    return compare_scores(dict(gr=reference["gr"],clock_only=clock["add"],
                               add=panel["add"],smooth=panel["smooth"]))


def compare_scores(cases):
    gr=cases["gr"]
    rows={}
    for name,q in cases.items():
        delta=np.array(q["prediction"])-gr["prediction"]
        z=dict(n=q["n"],missing=q["missing"],scored=q["scored"],spread=q["spread"],
               max_sky_mas=float(max(abs(delta[:-19]))),max_spectrum_kms=float(max(abs(delta[-19:]))))
        if q["scored"]:
            z.update(tails=composition.tails(q),passed=q["passed"],interval=q["conditional95"])
            if gr["scored"]:
                z["distance"]=composition.distance(delta,composition.metric(gr))
        rows[name]=z
    return rows


def early(case):
    packets,hashes=parents("progress-motion")
    if len(packets)!=star.CASES[case]:
        raise ValueError("incomplete early panel")
    panel=star.reduce(packets,None,case_only=case,laws=PAIR)[case]
    path=HERE.parent/(case+"-composition.json")
    archived=json.loads(path.read_text())
    if archived["result"]["case"]!=case or archived["run"]["status"]!="completed":
        raise ValueError("wrong archived scores")
    baseline=archived["result"]
    gr=baseline["results"]["gr"]
    # Archived compact copies omit the bootstrap covariance. Only compare measured tails.
    ulps=match_inputs(panel,baseline["observations"])
    tails={k:composition.tails(v) if v["scored"] else None for k,v in
           (("gr",gr),("clock_only",baseline["results"]["add"]),("add",panel["add"]),
            ("smooth",panel["smooth"]))}
    return dict(case=case,panel=panel,tails=tails,inputs=hashes,reference=archived["sha256"],
                covariance_ulps=ulps)


def joint():
    reports,inputs={},{}
    for job in PLAN["comparators"]+PLAN["studies"]:
        if job["study"]=="progress-action-checks":
            continue
        reports[job["study"]],inputs[job["score"]]=verified(job)
    new,ref,clock=[reports[k]["panels"] for k in ("progress-motion","progress-star-0","progress-star-1")]
    steps={k:[match_inputs(new[k],p[k]) for p in (ref,clock)] for k in star.CASES}
    result={k:contrast(new[k],ref[k],clock[k]) for k in star.CASES}
    solar=reports["progress-mercury"]
    stability=reports["progress-motion-precision"]
    ulps=match_lasers(stability["lithium"],reports["progress-motion"]["lithium"])
    return dict(stellar=result,covariance_ulps=steps,mercury=solar["summary"],lithium=stability["lithium"],
                precision=stability["worst"],stable=stability["stable"],laser_ulps=ulps,inputs=inputs)


if __name__=="__main__":
    task=sys.argv[1]
    evidence("comparison",joint() if task=="joint" else early(task))
    verdict("diagnostic")
