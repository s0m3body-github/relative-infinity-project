"""Compare signed displacements across two solvers at common physical settings."""
from pathlib import Path
import json
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict

HERE=Path(__file__).parent


def read(item):
    path=Path("/parents")/(item["score"]+".json")
    packet=json.loads(path.read_bytes())
    r=packet["run"]
    if (r["id"]!=item["score"] or r["revision"]!=item["revision"]
            or r["recipe"]!=item["study"]+"-score" or r["status"]!="completed"
            or not verified_steps(r,packet["receipts"])):
        raise ValueError("unmatched study")
    file,=packet["files"].values()
    z=file["data"]
    if len(z["inputs"])!=item["total"]-1:
        raise ValueError("missing protocol")
    return z,sha(path)


def compare():
    jobs=json.loads((HERE/"jobs.json").read_text())["studies"]
    reports={}
    inputs={}
    for job in jobs:
        reports[job["study"]],inputs[job["score"]]=read(job)
    exact=reports["connect-drift"]["results"]
    implicit={tuple(row["setting"]):row for row in reports["connect-current"]["rows"]}
    remap={"medium":"medium","fine":"fine","time":"late","space":"dense","momentum":"wide"}
    out=[]
    for row in exact:
        if row["variant"]!="intact":
            continue
        tag,T=row["path"],row["ms"]
        paired={}
        for g,key in remap.items():
            direct=row["fit"]+row["signed_changes"][g]
            trial=implicit[tag,T,key]
            paired[g]=dict(direct=direct,centred=trial["fit"],difference=direct-trial["fit"],
                           continuity=trial["continuity"])
        vals=[v[k] for v in paired.values() for k in ("direct","centred")]
        out.append(dict(path=tag,ms=T,limits=[min(vals),max(vals)],pairs=paired,
                        slow=row["limit"],direct=row["measured"],centred=implicit[tag,T,"fine"]["measured"]))
    if len(out)!=19:
        raise ValueError("missing controls")
    return dict(rows=out,inputs=inputs,controls=[r for r in exact if r["variant"]!="intact"])


if __name__=="__main__":
    evidence("review",compare())
    verdict("diagnostic")
