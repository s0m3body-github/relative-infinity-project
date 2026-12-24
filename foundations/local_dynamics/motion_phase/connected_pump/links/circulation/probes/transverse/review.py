"""Join the frozen scheduler reductions with no best-grid or best-speed selection."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict

ROOT=Path(__file__).parent
KEYS=("forward","transverse","side_excess","work")
FAST=("2.5","5","15")
ALL=FAST+("10","20","30","40","50","60","sliding","forward")


def gather(name):
    specs=json.loads((ROOT/"jobs.json").read_text())["studies"]
    groups=json.loads((ROOT/"groups.json").read_text())
    plan={x["study"][9:]:x for x in specs}
    rows={}
    hashes={}
    for key in groups[name]:
        spec=plan[key]
        path=Path("/parents")/(spec["score"]+".json")
        packet=json.loads(path.read_bytes())
        run=packet["run"]
        if (run["id"]!=spec["score"] or run["recipe"]!=spec["study"]+"-score"
                or run["revision"]!=spec["revision"] or run["status"]!="completed"
                or not verified_steps(run,packet["receipts"])):
            raise ValueError("unverified reduction")
        report=packet["files"]["summary.json"]["data"]
        if len(report["inputs"])!=spec["total"]-1 or set(report["inputs"])!=set(run["after"]):
            raise ValueError("input coverage")
        hashes[spec["score"]]=sha(path)
        for g,grid in report["rows"].items():
            for level,cases in grid.items():
                target=rows.setdefault(g+"/"+level,{})
                if target.keys() & cases.keys():
                    raise ValueError("duplicate transfer")
                target.update(cases)
    return rows,hashes


def compare(rows):
    summaries={}
    for key,cases in rows.items():
        for method in ("local","wave"):
            series={d:q[method] for d,q in cases.items() if method in q and "measurement" in q[method]}
            if not series:
                continue
            scores={d:y["measurement"] for d,y in series.items()}
            misses=[d for d,s in scores.items() if not s["within_two"]]
            transverse={}
            if "forward" in series:
                v=series["forward"]
                transverse=dict(positions=v["positions"],points=v["conditional_S8a"],
                                max_plotted_units=max(abs(x["plotted_errors"]) for x in v["conditional_S8a"]))
            summaries[key+"/"+method]=dict(complete=set(scores)==set(ALL),hits=len(scores)-len(misses),
                missed=misses,scores=scores,conditional_transverse=transverse,
                side_excess={d:v["side_excess"] for d,v in series.items()},
                max_energy_error=max(v["energy_error"] for v in series.values()),
                max_norm_error=max(v["action_error"] for v in series.values()),
                max_subgrid_spread=max(v["shift_spread"] for v in series.values()))
    diagnostics={}
    for d in ALL:
        records={level:q[d] for level,q in rows.items() if d in q}
        if not records:
            continue
        out={}
        for key,q in records.items():
            if "local" in q:
                out[key]=dict(solver_gap=q["local_minus_wave"],map_rms=q["map_rms"])
        for src,ref,sign in (("back","tight",-1),("offset","tight",1),("zero12","twelve",1),
                             ("time12","twelve",1),("wide12","twelve",1),("tight","match",1),
                             ("basis","base",1),("many","base",1),("half","base",1),
                             ("twelve","base",1),("denser","dense",1)):
            a,b=records.get("full/"+src),records.get("full/"+ref)
            if a and b:
                out[src+"_vs_"+ref]={m:{k:a[m][k]-(sign if k in ("forward","transverse") else 1)*b[m][k]
                    for k in KEYS} for m in ("local","wave") if m in a and m in b}
        for family,levels in (("spectral",("base","basis","half","many")),
                              ("finite",("twelve","time12","zero12","wide12"))):
            for m in ("local","wave"):
                values={l:records["full/"+l][m] for l in levels if m in records.get("full/"+l,{})}
                if len(values)<2:
                    continue
                q=[v["measurement"] for v in values.values()]
                out[family+"_"+m]=dict(levels=list(values),range=[min(v["predicted"] for v in q),
                    max(v["predicted"] for v in q)],all_inside=all(v["within_two"] for v in q),
                    changes_window=len(set(v["within_two"] for v in q))>1)
        if "full/base" in records:
            target=records["full/base"]["wave"]
            out["dynamic_minus_control"]={g:{k:target[k]-records[g]["wave"][k] for k in KEYS}
                for g in ("bare/surface","projected/surface","compensated/base","soft/base","stiff/base")
                if g in records}
        diagnostics[d]=out
    return dict(results=summaries,diagnostics=diagnostics)


if __name__=="__main__":
    group=sys.argv[1]
    rows,hashes=gather(group)
    result=compare(rows)
    if group=="all":
        for key in ("full/base/wave","full/twelve/wave","full/twelve/local",
                    "bare/surface/wave","projected/surface/wave",
                    "soft/base/wave","stiff/base/wave","compensated/base/wave"):
            if not result["results"][key]["complete"]:
                raise ValueError("incomplete "+key)
    evidence("comparison",dict(inputs=hashes,**result))
    verdict("diagnostic")
