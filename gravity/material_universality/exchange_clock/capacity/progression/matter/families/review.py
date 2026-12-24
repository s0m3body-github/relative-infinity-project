"""Keep a failed trajectory, a failed kinetic assumption and an uninformative fit separate."""
from pathlib import Path
import json
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import law

HERE=Path(__file__).parent


def read(item,names=law.NEW):
    path=Path("/parents")/(item["score"]+".json")
    packet=json.loads(path.read_bytes())
    r=packet["run"]
    if (r["id"]!=item["score"] or r["revision"]!=item["revision"]
            or r["recipe"]!=item["study"]+"-score" or r["status"]!="completed"
            or not verified_steps(r,packet["receipts"])):
        raise ValueError("unmatched transfer")
    z=packet["files"]["comparison.json"]["data"]
    if len(z["inputs"])!=item["total"]-1 or set(z["summary"])!=set(names):
        raise ValueError("incomplete observations")
    return z["summary"],sha(path)


def compare():
    jobs=json.loads((HERE/"jobs.json").read_text())["studies"]
    reports={}
    inputs={}
    for job in jobs:
        reports[job["study"]],inputs[job["score"]]=read(job)
    fix=json.loads((HERE/"repair.json").read_text())
    corrected,inputs[fix["score"]]=read(fix,("half",))
    solar_set=reports["progress-family-solar"]
    wrong=solar_set["half"]
    solar_set["half"]=corrected["half"]
    data=json.loads((HERE/"survey.json").read_text())
    out={}
    for name in law.NEW:
        z=data["laws"][name]
        orbital=reports["progress-family-orbit"][name]
        solar=reports["progress-family-solar"][name]
        if len(orbital)!=11 or len(solar)!=3:
            raise ValueError("lost observations")
        out[name]=dict(both_lithium=all(r["pass"] for r in z["lithium"].values()),
             solar_rms_m=solar["central"]["fine"]["rms_m"],
             all_below_raw430=all(r["both_below"] for r in solar.values()),
             all_above_or_equal_raw430=all(r["neither_below"] for r in solar.values()),
             maximum_sky_mas=max(r["product_mas"] for r in orbital.values()),
             maximum_spectral_kms=max(r["product_kms"] for r in orbital.values()),
             maximum_refinement_kms=max(r["refinement_kms"] for r in orbital.values()),
             kinetic_counterexample=z["kinetic_failures"][:1],
             unstable_example=[r for r in z.get("traces",[]) if r["radius"]>=1.][:1])
    return dict(rows=out,inputs=inputs,survey=data["sha256"],
                superseded_weak_force=wrong,restored_half=solar_set["half"],
                below_all=[k for k,q in out.items() if q["all_below_raw430"]],
                above_all=[k for k,q in out.items() if q["all_above_or_equal_raw430"]],
                remaining=[k for k,q in out.items() if q["all_below_raw430"]
                           and q["both_lithium"] and not q["kinetic_counterexample"]])


if __name__=="__main__":
    evidence("family",compare())
    verdict("diagnostic")
