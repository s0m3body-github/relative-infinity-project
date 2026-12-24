"""Cross-check every shared source with the surface study and retain adverse changes."""
from pathlib import Path
import json
from rip_queue.data import sha
from rip_queue.science import evidence,verdict

HERE = Path(__file__).parent
FILES = ("results.json","resolution.json","matched.json","audit.py")
TOL = 1.e-10


def review():
    direct,high,matched = [json.loads((HERE/file).read_bytes()) for file in FILES[:3]]
    if any(z["flags"] or not z["tests"]["ok"] for z in (direct,high)):
        raise ValueError("unresolved parent checks")
    for record in matched:
        raw = high["rows"][record["key"]+"-clock-0"]
        if (raw["four"]!=record["original"] or raw["adjusted_four"]!=record["adjusted"]
                or record["job"] not in high["inputs"]):
            raise ValueError(record["key"])
    changes,examples,maximum,flags = {},{},{},[]
    overlap,unmatched = 0,[]
    for key,v in direct["rows"].items():
        n,w,shape,pl,normal,step,m,launch,rule = key.split("-")
        base = "-".join((n,w,shape,pl,normal,step,m))
        if base not in high["rows"]:
            unmatched.append(key)
            continue
        overlap += 1
        z = high["rows"][base][rule][high["launches"].index(launch)]
        a,b = v["peak"],v["end"]
        readings = dict(peak=a["defect"]-abs(z[0]),end=b["torque"]-z[1],
                        source=b["source"]-sum(z[2:5]),static=b["static"]-z[5],
                        component=b["component_transfer"]-z[6],omitted=a["no_spin"]-z[7])
        for item,val in readings.items():
            maximum[item] = max(maximum.get(item,0.),abs(val))
            if abs(val)>TOL:
                flags.append([key,item,val])
    for key,output in high["rows"].items():
        n,w,shape,pl,normal,step,m = key.split("-")
        for i,launch in enumerate(high["launches"]):
            for rule in ("pair","four"):
                before,after = (output[k][i][0] for k in (rule,"adjusted_"+rule))
                delta = abs(after)-abs(before)
                tag = "increased" if delta>TOL else ("decreased" if delta< -TOL else "within")
                names = ["all"]
                if step=="clock" and m=="0":
                    names.append("primary")
                    if n=="256":
                        names.append("finest")
                for name in names:
                    group = "-".join((name,pl,rule,launch))
                    counts = changes.setdefault(group,dict(increased=0,decreased=0,within=0))
                    counts[tag] += 1
                    example = examples.setdefault(group,{})
                    if tag not in example or abs(delta)>abs(example[tag]["delta"]):
                        example[tag] = dict(key=key,before=before,after=after,delta=delta)
    return dict(sources={k:sha(HERE/k) for k in FILES},tolerance=TOL,flags=flags,maximum=maximum,
                matched=overlap,unmatched=unmatched,controls=len(matched),changes=changes,examples=examples)


if __name__=="__main__":
    result = review()
    evidence("summary",result)
    verdict("gap" if result["flags"] else "diagnostic")
