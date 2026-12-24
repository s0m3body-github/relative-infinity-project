"""Cross the signed pulse, equilibrium and retained observations without refitting."""
import csv
from collections import Counter
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict
from . import shell as s, transfer as t

HERE = Path(__file__).parent


def review(pilot):
    doc = json.loads((HERE/"jobs.json").read_text())
    plan = {row["id"]:row for row in doc["controls"]}
    for study in doc["studies"]:
        if pilot and study["study"]=="shell-transfer":
            continue
        plan[study["score"]] = dict(recipe=study["study"]+"-score",revision=study["revision"],
            parameters={},after=study["inputs"],count=study["total"]-1)
    packets,hashes = load(plan)
    by_name = {v["recipe"]:packets[k] for k,v in plan.items()}
    old = by_name["consolidation-review"]["comparison.json"]
    if old!=json.loads((HERE.parent/"results.json").read_text()):
        raise ValueError("unmatched prior consolidation")
    checks = [v["checks.json"] for k,v in by_name.items() if k.endswith("-check")]
    if sorted(r["tests"] for r in checks)!=[2,3,3,4,4]:
        raise ArithmeticError("missing regression tests")
    scores = {k:v["summary.json"] for k,v in by_name.items() if k.endswith("-score")}
    for row in scores.values():
        if any(row["archive"].get(k)!=h for k,h in s.hashes().items()):
            raise ValueError("different stars")
    nodes = {}
    if (HERE/"nodes.csv").exists():
        with (HERE/"nodes.csv").open() as f:
            saved = list(csv.DictReader(f))
        for study in doc["studies"]:
            jobs = [r for r in saved if r["id"]==study["id"]]
            if sorted(j["job"] for j in jobs)!=sorted(study["inputs"]+[study["score"]]):
                raise ValueError("incomplete host snapshot")
            nodes[study["study"]] = dict(Counter(r["host"] or "unassigned" for r in jobs))
    stable,pulse,ray,radius = [scores["shell-"+k+"-score"] for k in ("stability","pulse","ray","radius")]
    frozen = t.D["frozen_before_transfer"]
    if {r["label"] for name,r in t.ARCHIVE.items() if name in frozen}!=set(radius["summary"]["core"]["central"]):
        raise ValueError("candidates changed")
    for item in t.ARCHIVE.values():
        for axis in t.m.AXES:
            source = item[axis]
            if source["receipt"]!=radius["inputs"][source["id"]]:
                raise ValueError("mismatched archived curve")
    example = "rep1/0/out/single"
    agreement = {}
    for law in s.LAWS:
        a = np.array(pulse["example"][law]["observed"])
        b = np.array(ray["example"][law]["one"])
        agreement[law] = float(np.linalg.norm(a-b)/np.linalg.norm(b))
    markers = {}
    for law in s.LAWS[1:]:
        c = ray["rows"][example]["one"][law]
        a = pulse["rows"][example]["contrasts"][law]
        markers[law] = dict(local=c["endpoints"],finite=c["series"][-1],direct=a["difference"],
                             echo=ray["rows"][example]["echo"][law]["series"][-1])
    transfer = None
    if not pilot:
        held = scores["shell-transfer-score"]
        if held["archive"]!=t.archive():
            raise ValueError("changed validation inputs")
        transfer = dict(flags=held["flags"],selected={k:held["summary"][k] for k in frozen},
                        controls={k:v for k,v in held["summary"].items() if k not in frozen})
    return dict(pilot=pilot,inputs=hashes,checks=checks,node_snapshot=nodes,
                parity=old["wider"],cold_logg=s.anchors("helium","0")[0]["logg_z"],
                modes=stable["classifications"],pulse=pulse["statistics"],rays=ray["counts"],
                wave_mismatch=agreement,example=markers,
                flags={k:v.get("flags",[]) for k,v in scores.items()},
                screen={k:dict(total=v["total"],central=v["central"],all_offsets=v["all_offsets"],
                                flags=v["flags"]) for k,v in radius["summary"].items()},
                transfer=transfer,scope="No change to the original parity record.")


if __name__=="__main__":
    evidence("comparison",review(sys.argv[1]=="pilot"))
    verdict("diagnostic")
