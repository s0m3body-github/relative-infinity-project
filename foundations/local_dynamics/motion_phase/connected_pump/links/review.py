"""Compare two laboratory readings and each distinct direction protocol on the same grid."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence,verdict
from .. import pump
from . import protocol as p,exchange,spectral


def read(item,revision,count):
    path=Path("/parents")/(item["score"]+".json")
    packet=json.loads(path.read_bytes())
    r=packet["run"]
    if (r["id"]!=item["score"] or r["revision"]!=revision or
            r["recipe"]!=item["study"]+"-score" or r["status"]!="completed"
            or not verified_steps(r,packet["receipts"])):
        raise ValueError("unmatched summary")
    z=packet["files"]["comparison.json"]["data"]
    if len(z["inputs"])!=count:
        raise ValueError("missing runs")
    return z,sha(path)


def contrast(local,ref):
    if set(local)!=set(p.PATHS) or set(ref)!=set(p.PATHS):
        raise ValueError("path")
    out={}
    for path in p.PATHS:
        trial=local[path]
        benchmark=ref[path]
        target=benchmark["all_grids"]["wide"]
        if trial["protocol"]!=target["protocol"] or trial["protocol"]!=list(p.setting(path)):
            raise ValueError("different protocols")
        for q in (trial,target):
            if q["measurement"]!=pump.score(path,q["fit"]):
                raise ValueError("observation changed")
        delta=trial["fit"]-target["fit"]
        out[path]=dict(local=trial["fit"],reference=target["fit"],difference=delta,
             cycle_differences=[x-y for x,y in zip(trial["position"],target["position"],strict=True)],
             sensitivity=benchmark["max_fine_change"],local_score=trial["measurement"],
             reference_score=target["measurement"],overlap=trial["minimum_overlap"],
             crossing=trial["crossing"],norm_error=trial["norm_error"])
    return out


def evaluate():
    plan=json.loads(Path(__file__).with_name("jobs.json").read_text())
    refs={row["study"]:row for row in plan["studies"]}
    inputs={}
    def load(key,grids):
        r=refs[key]
        z,inputs[r["score"]]=read(r,r.get("score_revision",plan["reduction_revision"]),
                                   len(p.PATHS)*grids)
        return z
    ref=load("drift-spectrum",len(spectral.GRIDS))["rows"]
    local=load("drift-contacts",len(exchange.GRIDS)*len(exchange.LAWS))["results"]
    results={}
    for name in exchange.LAWS:
        results[name]={}
        for g in exchange.GRIDS:
            r=local[name][g]
            rows=contrast(r["rows"],ref)
            results[name][g]=dict(rows=rows,both_measurements=r["both"],
               first_five=r["first_five"],sign_reversal=r["first_five"][0]>0>r["first_five"][1],
               reversibility_error=r["reverse_defect"],fixed=rows["fixed"]["local"],
               depth20=r["contrast20"],depth30=r["contrast30"],
               min_preparation_overlap=min(t["overlap"] for t in rows.values()),
               maximum_fast_difference=max(abs(t["difference"]) for k,t in rows.items()
                                           if k.startswith("fast")))
    return dict(results=results,inputs=inputs)


if __name__=="__main__":
    evidence("review",evaluate())
    verdict("diagnostic")
