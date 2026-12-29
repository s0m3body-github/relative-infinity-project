"""Replay all strict paid gains. The row selection uses exact prior probabilities."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .switch import final
from .body import Life

DATA = json.loads(Path(__file__).with_name("driftbody.json").read_text())["results"]
PARTS = sorted(k+t for k,row in DATA.items() if k!="tests"
               for t,z in row["rows"].items() if z[4]!=z[5])


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_switch")
    a,g,c,h,loop,e,m,n = map(int,k)
    z = final(Life((a,g,c,7),h,loop),(e,m),n)
    ref = DATA[k[:5]]["rows"][k[5:]]
    z["all"] = F(ref[5])
    if not z["cut"]<=z["live"]==F(ref[4])<=z["last"]<=z["all"] or z["all"]==z["live"]:
        raise ArithmeticError("restricted order")
    return plain(dict(flags=[],**z))


def review(rows):
    report = {}
    for h in "01":
        data = [(k,rows[k]) for k in PARTS if k[3]==h]
        gaps = [(F(z["last"])-F(z["live"]),k) for k,z in data]
        report[h] = dict(cases=len(data),peak=max(gaps),
            strict={key:sum(F(z[key])>F(z["live"]) for k,z in data)
                    for key in ("count","side","bit","last")},
            full={key:sum(F(z[key])==F(z["all"]) for k,z in data)
                  for key in ("count","side","bit","last")},
            cut=sum(F(z["last"])>F(z["cut"]) for k,z in data))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report))


if __name__=="__main__":
    submit("driftswitch",PARTS,["switch-plan.md","driftbody.json","design.py","body.py",
           "switch.py","test_switch.py"],evaluate,review)
