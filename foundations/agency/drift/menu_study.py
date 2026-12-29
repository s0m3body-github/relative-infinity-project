"""Find the first control excluded by the buy-or-wait restriction."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .menu import TwoActions

DATA = json.loads(Path(__file__).with_name("driftlatch.json").read_text())["results"]
PARTS = sorted(k for k in DATA if k!="tests" and DATA[k]["latch"]!=DATA[k]["all"])


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_menu","foundations.agency.drift.test_latch")
    a,g,c,h,loop,e,m,n = map(int,k)
    z = TwoActions(a,g,c,h).run((e,m),n)
    if loop or z["all"]!=F(DATA[k]["all"]) or z["latch"]<F(DATA[k]["latch"]):
        raise ArithmeticError("mismatch")
    return plain(dict(flags=[],**z))


def review(rows):
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(PARTS),
             reached=sum(rows[k]["latch"]==rows[k]["all"] for k in PARTS),
             frozen=sum(rows[k]["frozen"]==rows[k]["all"] for k in PARTS),
             extra=sorted(set(v["pair"] for k in PARTS for v in rows[k]["branches"].values()
                          if F(v["old"])<F(v["values"][3]))))


if __name__=="__main__":
    submit("driftmenu",PARTS,["latch-plan.md","driftlatch.json","latch.py",
          "test_latch.py","menu.py","test_menu.py"],evaluate,review)
