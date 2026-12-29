"""Score immutable hardware, open programs and directly programmable stations."""
from fractions import Fraction as F
import json
from pathlib import Path

from .batch import plain, submit, tests
from .questions import compare

PARTS = list(map(str,range(33)))


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.probes.test_questions",
                     "foundations.agency.odds.test_coins")
    b = F(int(k),32)
    rows = {str(n)+str(c):compare(b,n,c) for n in range(1,7) for c in (1,3)}
    if b == F(1,2):
        prior = json.loads((Path(__file__).parent.parent/"odds/oddsprior.json").read_text())
        for n in range(1,7):
            if rows[str(n)+"3"]["free"] != F(prior["results"][str(n)]["mortal"]["loss"]):
                raise ArithmeticError("old recording")
    return plain(dict(flags=[],rows=rows))


def review(rows):
    def gains(name,against):
        data = [(F(z[against])-F(z[name]),int(k),int(key[0]),int(key[1]))
                for k in PARTS for key,z in rows[k]["rows"].items()]
        pos = [r for r in data if r[0]>0]
        return dict(count=len(pos),maximum=max(data),
                    earliest=min((j,n,c) for d,j,n,c in pos) if pos else None)
    testsums = {"free":"schedule","locked":"open_lock","fixed_gate":"fixed_open",
                "schedule":"single"}
    return plain(dict(flags=[],tests=rows["tests"]["tests"],
        gains={k:gains(k,t) for k,t in testsums.items()},
        crossed=gains("fixed_gate","schedule"), selector=gains("free","fixed_gate")))


if __name__ == "__main__":
    submit("probefree",PARTS,["questions.py","test_questions.py","../odds/coins.py",
           "../odds/test_coins.py"],evaluate,review)
