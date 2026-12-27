"""Independent matrix trajectories at exceptions to the 41-speed result."""
from fractions import Fraction as F
import json
from . import copies as c, speed_study as parent, replace_study as old
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-copies"
FILES = [*parent.FILES,parent.__file__,*old.FILES,old.__file__,
        *(D/y for y in ("speed.json","replace.json","copies.py","test_copies.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
WINS = json.loads((D/"speed.json").read_bytes())["audit"]["wins"]
FOUND = [(int(tag[5:]),F(y["start"]),y["meter"],y["lap"],y["discard"])
         for tag,group in sorted(json.loads((D/"replace.json").read_bytes())["results"].items())
         for y in group.get("cases",())]
TARGET = ("polarized-copy","polarized-strong","polarized-triple")
PARTS = ["tests",*(f"backup{k}" for k in range(len(FOUND))),
         *(tag+"-"+a for tag in TARGET for a in ("lo","mid","hi","mix","invert","repeat"))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_copies")
    if part.startswith("backup"):
        v,x,m,t,score = FOUND[int(part[6:])]
        row = c.follow(v,x,m)
        row["lap"] = t
        row["discard"] = score
        if score>.9 and all("4" in s for s in row["where"][str(t)]):
            row["flags"].append("backup")
        return row
    tag,key = part.rsplit("-",1)
    _,v,m,l,h,x = WINS[tag]
    x = F(x)
    if key=="repeat":
        return c.period_check(v+(1 if v>0 else -1)*c.s.L*c.s.M,x)
    if key in ("lo","hi"):
        x = (31*F(l if key=="lo" else h)+x)/32
    if key=="mix":
        m = "+I"
    if key=="invert":
        m = ("+" if m[0]=="-" else "-")+m[1]
    row = c.follow(v,x,m)
    if key not in ("mix","invert") and not c.s.witness(v,x,m)[tag.split("-")[1]]:
        row["flags"].append("lost")
    return row


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for tag in TARGET:
        row = rows[tag+"-mid"]
        if any(rows[tag+"-"+k]["where"]!=row["where"] for k in ("lo","hi")):
            flags.append(tag)
        report[tag] = {k:row[k] for k in ("velocity","meter","gates","bell","counts","where")}
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=report,
                largest=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
