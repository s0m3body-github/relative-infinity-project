"""Two delivery routes and a scored answer that cannot be changed in transit."""
import json
from pathlib import Path

from . import carry as c
from .batch import submit, tests

PARTS = [f"a{i}" for i in range(64)]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_carry")
    i,j = divmod(int(k[1:]),8)
    e,m = i+1, j+1
    issued = json.loads(Path(__file__).with_name("issued").joinpath("carry.json").read_text())
    flags, trials = [], {}
    for r in (0, 8, 14, 16):
        z = c.front(e,m,r)
        if not (z["life_score"]<=z["own"]<=z["alive"]<=z["max_life"]
                and z["wait"]<=z["own"] and z["send0"]<=z["send1"]):
            flags.append(["dominance", r])
        if r==0 and (z["own"]>z["send0"] or z["own"]!=z["life_score"]):
            flags.append("fair")
        row = {name:str(x) for name,x in z.items() if name not in ("lines","crossings")}
        row["lines"] = [[str(x),str(y)] for x,y in z["lines"]]
        row["crossings"] = list(map(str,z["crossings"]))
        row["stay"] = z["send0"]<z["own"]
        row["invest"] = row["stay"] and z["wait"]<z["own"]
        row["diverge"] = row["invest"] and z["life_score"]<z["own"]
        earlier = issued["results"][k]["trials"][str(r)]
        if row!={key:v for key,v in earlier.items() if key!="executed"}:
            flags.append(["planner",r])
        a,b = c.orient(e,m,r)
        if (b[0]!=b[1] or b[0]!=tuple((x+y)/2 for x,y in zip(*a))
                or b[0][0]>z["own"] or b[0][1]>z["max_life"]):
            flags.append(["orientation",r])
        row["directed"] = [list(map(str,pair)) for pair in (*a,b[0])]
        if (e,m)==(5,8):
            row["executed"] = {}
            for name in ("locked","wait","scramble"):
                left, right = [c.follow(p,r,name) for p in (0,1)]
                avg = c.pool(left,right)
                balanced = [c.follow(p,r,name,True) for p in (0,1)]
                if balanced!=[avg,avg] or avg["score"]>z["own"]:
                    flags.append(["forward",r,name])
                row["executed"][name] = {label:{key:str(v) for key,v in result.items()}
                    for label,result in (("left",left),("right",right),("balanced",avg))}
                if row["executed"][name]["left"]!=earlier["executed"][name]:
                    flags.append(["original",r,name])
        trials[str(r)] = row
    return dict(flags=flags, start=[e,m], trials=trials)


def review(rows):
    counts = {r:{name:sum(rows[k]["trials"][r][name] for k in PARTS)
                 for name in ("stay","invest","diverge")} for r in ("0","8","14","16")}
    for r, group in counts.items():
        trials = [rows[k]["trials"][r] for k in PARTS]
        group["unequal"] = sum(z["directed"][0]!=z["directed"][1] for z in trials)
        group["optimal"] = sum(z["directed"][2][0]==z["own"] for z in trials)
    return dict(flags=[k for k in PARTS if rows[k]["flags"]], tests=rows["tests"]["tests"],
                counts=counts, example=rows["a39"]["trials"]["14"])


if __name__=="__main__":
    submit("carry", PARTS, ["continuity-plan.md", "orientation-plan.md", "issued/carry.json",
           "demand.py", "test_carry.py", "carry.py",
           "../lifetime/cell.py", "../lifetime/forward.py", "../lifetime/mark.py"], evaluate, review)
