"""Check the frozen comparisons on each complete preparation. No speed-specific selection."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import study
from .... import two

ROOT=Path(__file__).parent
DRIVES=tuple(two.BARS)+("forward","sliding")
LAWS=("local","wave")


def read(p):
    return json.loads(p.read_bytes())


def load(group):
    index={s["study"]:s for s in read(ROOT/"jobs.json")["studies"]}
    out={}
    hashes={}
    for name in read(ROOT/"groups.json")[group]:
        spec=index["tube2-"+name]
        job=spec["score"]
        path=Path("/parents")/(job+".json")
        packet=read(path)
        r=packet["run"]
        if (r["id"]!=job or r["revision"]!=spec["revision"] or r["recipe"]!=spec["study"]+"-score"
                or r["status"]!="completed" or not verified_steps(r,packet["receipts"])):
            raise ValueError("unverified score "+name)
        report=packet["files"]["summary.json"]["data"]
        if len(report["inputs"])!=spec["total"]-1 or set(report["inputs"])!=set(r["after"]):
            raise ValueError("incomplete study")
        hashes[job]=sha(path)
        for label,cases in report["rows"].items():
            dst=out.setdefault("twists" if name=="twists" else label,{})
            if dst.keys() & cases.keys():
                raise ValueError("overlapping studies")
            dst.update(cases)
    return out,hashes


def inspect(case,drive):
    y=np.array(case["image"])
    raw=np.array(case["moment"])
    if drive in ("forward","sliding"):
        if len(y)!=7:
            raise ValueError("six cycles")
        signal=np.arange(1,7)@y[1:]/91.
    else:
        if len(y)!=3:
            raise ValueError("two cycles")
        signal=y[2]/2
    measured=study.measure(drive,signal)
    if abs(measured["z"]-case["score"]["z"])>1.e-9:
        raise ArithmeticError("changed readout")
    return dict(measured=measured,raw=case["raw_score"],width=case["width"],width_ok=case["width_ok"],
                camera_effect=case["camera_effect"],edge=case["max_edge"],tail=case["tail"],
                phase_or_blur={k:v-signal for k,v in case["alternatives"].items()},
                signed_minus_raw=case["action_value"]-study.read(drive,raw[1:]),side=case["side"])


def scores(rows):
    baseline=ROOT.parents[2]/"tube"
    old=read(baseline/"curve.json")["data"]["rows"]["equal"]
    slopes=read(baseline/"slopes.json")["data"]["rows"]
    bulk=read(ROOT.parent/"audit.json")["data"]["series"]
    report={}
    for level in ("main","projected"):
        if level not in rows or not set(DRIVES).issubset(rows[level]):
            continue
        for prep in study.PREPS:
            for law in LAWS:
                data={d:inspect(rows[level][d][law]["cases"][prep],d) for d in DRIVES}
                def stats(which):
                    failed=[d for d,v in data.items() if not v[which]["within_two"]]
                    return dict(hits=len(data)-len(failed),missed=failed,
                                mean_abs_z=np.mean([abs(v[which]["z"]) for v in data.values()]))
                out=dict(camera=stats("measured"),moment=stats("raw"),
                         widths_outside=[d for d,v in data.items() if not v["width_ok"]],
                         rows=data)
                if prep=="equal":
                    for d,v in data.items():
                        original=(old[d]["nominal"][law]["y"] if d in old else
                                  slopes[d]["nominal"][law]["rows"]["equal"]["fit"])
                        v["old_trap"]=original
                        v["bulk"]=bulk["full/twelve/"+law][d]["predicted"]
                        v["camera_minus_old_trap"]=v["measured"]["predicted"]-original
                        v["raw_minus_bulk"]=v["raw"]["predicted"]-v["bulk"]
                report["/".join((level,prep,law))]=out
    return report


def numerical(rows):
    changes={}
    for drive in ("2.5","5","15"):
        levels={}
        for level,cases in rows.items():
            if drive not in cases:
                continue
            rec={}
            for law in LAWS:
                v=cases[drive][law]
                a=inspect(v["cases"]["equal"],drive)
                main=rows["main"][drive][law]["cases"]["equal"]["score"]["predicted"]
                sign=-1. if level=="inverse" else 1.
                y=sign*a["measured"]["predicted"]
                rec[law]=dict(value=y,shift=y-main,score=study.measure(drive,y),
                    width=a["width"],edge=a["edge"],tail=a["tail"],error=v["error"],
                    blur_and_pixel=a["phase_or_blur"],depth=v["depth"],
                    time_ms=study.config(drive,"main" if level=="twists" else level)["duration"])
            rec["difference"]=rec["local"]["value"]-rec["wave"]["value"]
            levels[level]=rec
        if levels:
            changes[drive]=levels
    return changes


def trajectories(rows):
    using=rows.get("main",{})
    out={}
    for law in LAWS:
        for p in study.PREPS:
            group={}
            for d in study.EXTRAS:
                if d not in using:
                    continue
                q=using[d][law]
                v=q["cases"][p]
                residuals=v["residuals"]
                # The origin establishes the displacement in both comparisons.
                z=[r["z"] for r in residuals[1:]]
                group[d]=dict(phase=q["phase"],period_ms=study.config(d,"main")["duration"],
                              image=v["image"],moment=v["moment"],side=v["side"],
                              residuals=residuals,edge=v["max_edge"],width=v["width"],
                              tail=v["tail"],mean_abs_z=np.mean(np.abs(z)))
            if "strong" in group and "weak" in group:
                a,b=group["strong"],group["weak"]
                group["strong_minus_weak"]=dict(measured=[x["observed"]-y["observed"]
                    for x,y in zip(a["residuals"],b["residuals"])],
                    predicted=(np.array(a["image"])-b["image"]).tolist(),
                    capture_shift=(np.array(a["phase"])-b["phase"]).tolist())
            if group:
                out[p+"/"+law]=group
    return out


if __name__=="__main__":
    group=sys.argv[1]
    rows,hashes=load(group)
    result=dict(series=scores(rows),changes=numerical(rows),trajectories=trajectories(rows))
    if group=="all" and (len(result["series"])!=20 or len(result["trajectories"])!=10):
        raise ValueError("missing full series")
    evidence("comparison",dict(inputs=hashes,**result))
    verdict("diagnostic")
