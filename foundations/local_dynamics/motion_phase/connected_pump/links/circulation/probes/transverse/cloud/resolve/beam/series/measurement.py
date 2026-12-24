"""Reconstruct the archived frames at the quoted depth. Never refit a propagation."""
import json
from pathlib import Path
import sys
from rip_queue.parallel_reductions import parents,verified_steps
from rip_queue.science import evidence,verdict
from ... import paired,reduce
from .... import study as s

ROOT=Path(__file__).parent
CASES={d:("half","clock") for d in ("2.5","5","15")}
CASES.update({d:("dense","curve") for d in ("10","20","30","40","50","60")})
CASES.update({d:("transfer","slopes") for d in ("forward","sliding")})


def reference():
    doc=json.loads((ROOT.parent.parent/"speed-evidence.json").read_text())
    r=doc["run"]
    if (r["id"]!="fb183c36b5c441a791ab55fe41754aad" or r["status"]!="completed"
            or not verified_steps(r,doc["receipts"])):
        raise ValueError("Missing original transfer")
    return doc["files"]["comparison.json"]["data"]["full"]


def archive(d):
    level,label=CASES[d]
    name="tube3-"+label
    packets,hashes=parents(name)
    specs=json.loads((ROOT.parent.parent/"jobs.json").read_text())["studies"]
    source,=(r for r in specs if r["study"]==name)
    for path in Path("/parents").glob("*.json"):
        if json.loads(path.read_bytes())["run"]["revision"]!=source["revision"]:
            raise ValueError("Wrong baseline version")
    modes=("local","wave") if level=="transfer" else ("pair",)
    groups={m:{} for m in modes}
    for p,files in packets:
        raw=files["propagation.json"]
        if (p["drive"]!=d or p["level"]!=level or any(raw[k]!=x for k,x in p.items())):
            raise ValueError("Exposure changed")
        groups[p["mode"]][p["twist"],p["block"]]=raw
    twists=["-0.5","0.5"]
    controls={}
    for m,items in groups.items():
        if set(items)!={(t,str(j)) for t in twists for j in range(s.KEEP//s.WIDTH)}:
            raise ValueError("Incomplete nominal control")
        controls.update(reduce.combine(d,level,m,twists,items,save_pixels=True))
    ref=reference()
    for law in ("local","wave"):
        for p in s.PREPS:
            row=ref[p+"/"+law]["rows"][d]
            case=controls[law]["cases"][p]
            if (abs(row["fit"]["predicted"]-case["score"]["predicted"])>2e-6 or
                abs(row["raw"]-case["raw_score"]["predicted"])>2e-6 or
                row["fit"]["within_two"]!=case["score"]["within_two"]):
                raise ValueError("Original camera score changed")
    return dict(inputs=hashes,drive=d,controls=controls)


if __name__=="__main__":
    if sys.argv[1]=="archive":
        data=archive(sys.argv[2])
    else:
        d,m,l=sys.argv[2:]
        row=paired.run(d,l,m,"0.5","0",pilot=True)
        data=dict(drive=d,level=l,mode=m,phase=row["phase"],timing=row["timing"],
                  steps={k:v["steps"] for k,v in row["parts"].items()})
    evidence("summary",data)
    verdict("diagnostic")
