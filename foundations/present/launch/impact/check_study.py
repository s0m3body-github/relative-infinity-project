"""Replay each supplied output, then apply exactly the same method to the forecast."""
import json
from .assess import HERE as D, binary, bounds, decide, difference, flashes, summary
from synthesis.consolidation.world.relational.reflector.batch import run, tests

FILES = [*(D/f for f in ("__init__.py","protocol.md","push.json","assess.py","test_assess.py",
                         "review/records.txt","review/launch_check.cpp","review/train_check.cpp",
                         "review/train_linear.cpp")), D.parent/"timing.json",
         f"rip_queue/studies/present-impact.json", f"rip_queue/recipes/present-impact-run.json",
         f"rip_queue/recipes/present-impact-score.json"]


def parse(line):
    kind, *args = line.split()
    return [kind, *map(float, args)]


def archive():
    records = {}
    for line in (D/"review/records.txt").read_text().splitlines():
        if line.startswith("FILE "):
            name = line[5:-4].split("/")
            key = name[0] if len(name)==1 else name[0]+"_"+name[1][1:].replace(".","p")
            if key in records or "241p8125" in key:
                raise ValueError(key)
            records[key] = []
        else:
            records[key].append(parse(line))
    return records


SUPPLIED = archive()
FORECAST = [f"study_{m}_{n}_241p8125_{s}_48" for m, pitches in
            [(2,(16,32,64,128)), (4,(16,32,48))] for n in pitches for s in (1,-1)]
PARTS = ["tests", *SUPPLIED, *FORECAST]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_assess")
    kind, *args = part.replace("p",".").split("_")
    code = dict(cubic="train_check", rays="train_linear").get(kind, "launch_check")
    lines = binary("review/"+code+".cpp", args or ["calibrate"]).splitlines()
    raw = [parse(line) for line in lines]
    diff = difference(raw, SUPPLIED.get(part,raw))
    row = dict(raw=raw, difference=diff if part in SUPPLIED else None)
    flags = [] if diff < 1e-8 else ["replay"]
    if kind=="study":
        if raw[0] != ["M", *map(float,args[:4])]:
            raise ValueError("parameters")
        row.update(summary(raw))
        q = [z for z in raw if z[0]=="Q"]
        if len(q)!=22:
            raise ValueError("charge records")
        row["closure"] = [max(abs(z[i]) for z in q) for i in (11,12)]
        if max(row["closure"])>=1e-10:
            flags.append("flux")
        if part in FORECAST:
            row["inside"] = bounds(row["values"],int(args[3]))
            if not row["inside"]:
                flags.append("intervals")
    elif kind=="calibration":
        cases = []
        for j in range(0,len(raw),4):
            tag, n, v = raw[j]
            panel = raw[j+1:j+4]
            decision = decide([(r[3],r[5],r[6],r[7]) for r in panel])
            cases.append([n,v,decision,max(abs(z[8]) for z in panel)])
            if n>=32 and abs(v)<=.0002 and decision != ("left" if v<0 else "right" if v>0 else "abstain"):
                flags.append([n,v,decision])
        row["decisions"] = cases
    else:
        row.update(flashes(raw))
    return dict(**row,flags=flags)


def review(rows):
    flags = []
    check = json.loads((D.parent/"timing.json").read_text())["results"]
    errors = []
    for j,d in [(1933,"241p625"), (1934,"241p75")]:
        for n in (16,32,64):
            data = rows[f"study_2_{n}_{d}_1_144"]["raw"]
            drift = [r[7] for r in data if r[0]=="Q" and r[1]==0 and r[2] in (8,12,16)]
            errors.extend(abs(a-b) for a,b in zip(drift,check[f"plus-{j}-{n}"]["late"]["drift"],strict=True))
    forecast = {k:{f:rows[k][f] for f in ("values","inside","decision","residual")} for k in FORECAST}
    if max(errors)>1e-9:
        flags.append("original 18")
    if not all(z["inside"] for k,z in forecast.items() if k.startswith(("study_4_16_", "study_4_32_"))):
        flags.append("frozen test")
    symmetry = max(abs(a+b) for k,z in forecast.items() if "_-1_" in k for a,b in
                   zip(z["values"],forecast[k.replace("_-1_", "_1_")]["values"]))
    if symmetry>1e-3:
        flags.append("reflection")
    return dict(tests=rows["tests"]["tests"], reproduced=len(SUPPLIED),
                worst=max(rows[k]["difference"] for k in SUPPLIED),
                timing=max(errors), closure=[max(z["closure"][i] for z in rows.values() if "closure" in z)
                                             for i in (0,1)],
                forecast=forecast, symmetry=symmetry, flags=flags)


if __name__=="__main__":
    run("present-impact", PARTS, FILES, evaluate, review)
