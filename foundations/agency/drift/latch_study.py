"""Check a physical spending gate against the unrestricted optimization."""
from fractions import Fraction as F
import json
from pathlib import Path
from .batch import plain, submit, tests
from .latch import Audit

DATA = json.loads(Path(__file__).with_name("driftswitch.json").read_text())["results"]
PARTS = sorted(k for k in DATA if k!="tests")


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_latch")
    a,g,c,h,loop,e,m,n = map(int,k)
    z = Audit(a,g,c,h).run((e,m),n)
    ref = DATA[k]
    if loop or z["blind"]!=F(ref["live"]) or z["all"]!=F(ref["last"]):
        raise ArithmeticError(("independent histories",k,z["all"],ref["last"]))
    return plain(dict(flags=[],**z))


def review(rows):
    report = {}
    for h in "01":
        data = [(k,rows[k]) for k in PARTS if k[3]==h]
        report[h] = {key:dict(strict=sum(F(v[key])>F(v["blind"]) for k,v in data),
                              hit=sum(v[key]==v["all"] for k,v in data),
                              peak=max((F(v[key])-F(v["blind"]),k) for k,v in data))
                     for key in ("zero","latch","frozen")}
        report[h]["cut"] = sum(F(v["cut"])<F(v["latch"]) for k,v in data)
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report))


if __name__=="__main__":
    submit("driftlatch",PARTS,["latch-plan.md","driftswitch.json","latch.py",
          "test_latch.py"],evaluate,review)
