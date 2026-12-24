"""Collect the frozen transfers and report all alternatives and adverse outcomes."""
from pathlib import Path
import json

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict


def fields(data):
    out = {}
    for bits,summary in data["summary"].items():
        j = summary["pick"]
        cards = summary["cards"]
        out[bits] = dict(choice=data["rules"][j] if j is not None else None,
            beats_left=summary["beats_left"],beats_direct=summary["beats_matched"],
            reserved={tag:{data["rules"][i]:cards[i][tag] for i in
                   ([1,2,j-1,j] if j is not None else [1,2])} for tag in ("offset","fine")})
    return out


def clocks(data):
    parts = {}
    for key,row in data["rows"].items():
        mass,d,law,bits,n = key.split("/")
        kind = ("weak"+d if int(d)>=18 else "mass" if int(mass)==300 else "train")
        parts.setdefault(bits,{}).setdefault(kind,[]).append((key,row))
    out = {}
    def detail(group,index):
        def worst(k,stat="error"):
            return max(row[k][stat][index] for key,row in group)
        metrics = {k:worst(k) for k in ("lift","moving_lift","fall","first","motion","rest","drift")}
        bad = [key for key,row in group if row["wraps"]["hi"][index] or row["invalid"]["hi"][index]]
        signs = {k:[key for key,row in group if row[k]["lo"][index]<=0]
                 for k in ("lift","moving_lift","fall")}
        return dict(errors=metrics,score=max(metrics[k] for k in ("lift","moving_lift","fall")),
                  nonpositive=signs,invalid=bad,norm=worst("norm","hi"),
                  spread=worst("lift","spread"),count=len(group))
    def valid(card):
        return not any(card["nonpositive"].values()) and not card["invalid"] and card["norm"]<=.01
    for bits,group in parts.items():
        reports = {rule:{tag:detail(g,i) for tag,g in group.items()}
                   for i,rule in enumerate(data["rules"])}
        eligible = [k for k in data["rules"][1:] if not k.startswith("given")
                    and valid(reports[k]["train"])]
        choice = min(eligible,key=lambda k:reports[k]["train"]["score"],default=None)
        out[bits] = dict(choice=choice,all_rules=reports,transfer=choice is not None and
              all(valid(v) and v["score"]<=.01 for v in reports[choice].values()))
    return out


def sites(data):
    center = next(v for v in data["observations"] if v["panel"]=="4B" and int(v["site"])==0)
    def row(a):
        s = a["score"]
        return dict(pc=a["pc"],ps=a["ps"],bias=a["bias"],score=s,
                pulls={mode:z["delta"]/float(center["se"]) for mode,z in s["returns"].items()})
    return dict(observed=center,bounds=data["bounds"],cases=len(data["overview"]),
                proxy=[row(a) for a in data["proxy"]],
                selected={k:[row(a) for a in rows] for k,rows in data["selected"].items()})


def review():
    spec = json.loads(Path(__file__).with_name("transfer.json").read_text())["studies"]
    root = Path("/parents")
    if set(p.stem for p in root.glob("*.json"))!={r["score"] for r in spec}:
        raise ValueError("review requires all eight evaluations")
    results,hashes = {},{}
    for item in spec:
        key,job = item["name"],item["score"]
        path = root/(job+".json")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (r["id"]!=job or r["revision"]!=item["revision"] or
             r["recipe"]!="capacity-"+key+"-score" or r["status"]!="completed"
             or not verified_steps(r,d["receipts"])):
            raise ValueError("unexpected parent")
        data = d["files"]["readings.json"]["data"]
        if len(data["inputs"])!=item["cells"]:
            raise ValueError("incomplete study")
        hashes[job] = sha(path)
        reader = {"tagloss":sites,"coupled":fields,"area":fields,"header":fields}.get(key,clocks)
        results[key] = reader(data)
    return dict(studies=results,inputs=hashes)


if __name__=="__main__":
    evidence("review",review())
    verdict("diagnostic")
