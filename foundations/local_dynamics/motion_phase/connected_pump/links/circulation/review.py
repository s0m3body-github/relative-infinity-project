"""Compare signed transport and positive detector images on the same drive."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence,verdict
from ... import pump,trials
from . import grid,returns

ROOT=Path(__file__).parent


def read():
    studies=json.loads((ROOT/"jobs.json").read_text())["studies"]
    reports={}
    hashes={}
    for job in studies:
        name=job["study"]
        if not name.startswith("drift-"):
            continue
        path=Path("/parents")/(job["score"]+".json")
        packet=json.loads(path.read_bytes())
        r=packet["run"]
        if (r["id"]!=job["score"] or r["revision"]!=job["revision"]
                or r["status"]!="completed" or r["recipe"]!=name+"-score"
                or not verified_steps(r,packet["receipts"])):
            raise ValueError(f"unverified {name}")
        z=packet["files"]["summary.json"]["data"]
        if len(z["inputs"])!=job["total"]-1 or set(z["inputs"])!=set(r["after"]):
            raise ValueError("unmatched grid")
        hashes[job["score"]]=sha(path)
        reports[name[6:]]=z["rows"]
    return reports,hashes


def inspect(r):
    n=max(map(int,r["sampling"]))
    return r["sampling"][str(n//2)]["max_shift"]


def optical(r):
    out={}
    for path in grid.TARGETS:
        ref=r["populations"][path]["main"]
        q=ref["by_cycle"]
        integrated=np.cumsum([q[k] for k in ("ground_current","excited_current","interference")],axis=1)
        np.testing.assert_allclose(integrated.sum(0),ref["position"],atol=2e-8,rtol=0.)
        local=r["resolved"][path]
        out[path]=dict(reference=ref["position"],first_five=ref["fit"],sample_change=inspect(ref),
           split_fit=dict(zip(("ground","excited","interference"),map(trials.fitted,integrated))),
           excitation=q["excited"],dephased_slope=ref["fits"]["dephase"],
           reset_slope=ref["fits"]["reset"],
           refinement={k:dict(delta=x["fit"]-ref["fit"],sample_change=inspect(x))
                       for k,x in r["refine"][path].items()},
           contacts={k:dict(delta=x["fit"]-ref["fit"],sample_change=inspect(x),
                     excitation=x["by_cycle"]["excited"],position=x["position"]) for k,x in local.items()})
    return out


def delay(r):
    out={}
    for name in returns.SETTINGS:
        rows={}
        for path in (*grid.TARGETS,*grid.CONTROLS):
            target=path in grid.TARGETS
            ref=r["populations" if target else "controls"][path]["main"]
            q=r["return" if target else "image"][path][name]
            d=q["detector"]
            if path in pump.READINGS:
                for v in (ref,q,d):
                    m=v["measurement"]
                    if (m["observed"],m["width"])!=pump.READINGS[path] or m["predicted"]!=v["fit"]:
                        raise ValueError("reading")
            rows[path]=dict(detector=d["fit"],reference=ref["fit"],signed=q["fit"],
                     image_delta=d["fit"]-ref["fit"],conversion=d["signed_difference"],
                     detector_score=d["measurement"],reference_score=ref["measurement"],
                     sample_change=inspect(d),reference_change=inspect(ref),
                     maximum_negative=max(q["by_cycle"]["negative"]),
                     signal_change=max(abs(a-b) for a,b in zip(q["by_cycle"]["signal"],
                                                         q["by_cycle"]["initial_signal"])))
        both=all(rows[k]["detector_score"]["within_two"] for k in pump.READINGS)
        first=trials.fitted(r["image"]["forward"][name]["detector"]["position"][:5])
        out[name]=dict(rows=rows,both=both,forward_five=first,
                   reversal_sum=first+rows["backward"]["detector"],
                   closure20=rows["pass20"]["detector"]-rows["turn20"]["detector"],
                   closure30=rows["pass30"]["detector"]-rows["turn30"]["detector"])
    return out


def assess():
    r,inputs=read()
    ret=delay(r)
    first=json.loads((ROOT/"first.json").read_text())
    observed=r["image"]["forward"]["four"]
    expected=first["data"]["rows"]["forward"]["four"]
    np.testing.assert_allclose(observed["detector"]["position"],expected["detector"]["position"],
                               rtol=0.,atol=2e-12)
    return dict(inputs=inputs,depth30=optical(r),delayed=ret,
             offset={path:v["detector"]-ret["four"]["rows"][path]["detector"]
                     for path,v in ret["offset"]["rows"].items()},
             fast={path:{n:dict(chain_time_difference=cell["chain_time_difference"],
                            reference_sensitivity=cell["reference_sensitivity"],
                            uniform=cell["uniform"],four=cell["terms"]["4a"],
                            refined=cell["terms"]["4c"])
                         for n,cell in sites.items()} for path,sites in r["speed"].items()})


if __name__=="__main__":
    evidence("review",assess())
    verdict("diagnostic")
