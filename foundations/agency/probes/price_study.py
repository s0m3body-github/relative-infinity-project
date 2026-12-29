"""Keep all 64 endowments, deaths, gate settings and independent blind controls."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

from .batch import plain, submit, tests
from .price import compare, LEVELS

PARTS = [f"{i:02}{c}{t}" for i,c,t in product(LEVELS,(0,1),(0,1))]
OLD = json.loads((Path(__file__).parent.parent/"odds/oddsbody.json").read_text())["results"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_price","foundations.agency.odds.test_cut")
    b = F(int(k[:2]),16)
    copy,trust = map(int,k[2:])
    records = {}
    for fee,e,m in product((1,3),range(1,9),range(1,9)):
        z = compare((e,m),fee,copy,trust,b)
        old = OLD[str(fee)+k[2:]+str(e)]["records"][str(m)+"2"]
        if z["skip"] != F(old["blind"]) or b==F(1,2) and z["free"] != F(old["adaptive"]):
            raise ArithmeticError("previous")
        records[f"{fee}{e}{m}"] = z
    return plain(dict(flags=[],records=records))


def review(rows):
    data = [(k,t,z) for k in PARTS for t,z in rows[k]["records"].items()]
    def wins(a,c):
        found = [(F(z[c])-F(z[a]),k,t) for k,t,z in data if F(z[c])>F(z[a])]
        return dict(total=len(found),high=sum(t[0]=="3" for _,k,t in found),
                    peaks=max(found) if found else None,
                    levels=sorted(set(k[:2] for _,k,t in found)))
    report = {a:wins(a,"skip" if a=="pool" else a.replace("free","pool")) for a in
              ("free","lock_free","fixed_free","pool")}
    for label in ("","lock_","fixed_"):
        report[label+"needs_gate"] = wins(label+"free",label+"time")
        report[label+"needs_time"] = wins(label+"free",label+"route")
    report["strong"] = wins("fixed_free","pool")
    return plain(dict(flags=[],tests=rows["tests"]["tests"],cases=len(data),report=report))


if __name__ == "__main__":
    submit("probeprice",PARTS,["questions.py","price.py","test_price.py",
           "../odds/cut.py","../odds/test_cut.py"],evaluate,review)
